// Runs the firmware ELF in simavr as an ATmega2560 at 16 MHz, streams gcode over UART0 like a host
// would, and records the cycle counts between the SIM_MARK probes written to GPIOR0 (see Sim.h).
//
// usage: harness <firmware.elf> <simTrace addr> <__brkval addr> <setup.gcode> <job.gcode> <out prefix>
//        [wait|buffered] [stop-after-seconds] [max-seconds]
// env: HOST_GAP_MS waits that long after each ok before sending; DEBUG_FROM/DEBUG_TO (s) print probes.

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <simavr/sim_avr.h>
#include <simavr/sim_elf.h>
#include <simavr/avr_uart.h>
#include <simavr/sim_irq.h>

#define HZ 16000000ULL
#define TICK_CYCLES 160000ULL
#define RING 127
#define GPIOR0 0x3E

enum { ISR_START = 1, ISR_END, STEP_START, STEP_END, LINE_START, LINE_END, MOVE_START, MOVE_END,
       TICK_OVERRUN, IDLE, PLAN_START, PLAN_END };

typedef struct { char **v; int n; } lines_t;

static avr_t *avr;
static uint16_t traceAddr, brkAddr;
static FILE *logf, *tracef;
static avr_irq_t *uartIn;
static int xon = 1;

static unsigned char inq[1 << 16];
static int inqHead, inqTail;

static lines_t setup, job;
static int phase;              // 0 boot, 1 setup, 2 job, 3 draining after job, 4 done
static int nextLine, inflight[4096], inflightHead, inflightTail, inflightBytes;
static int buffered;
static uint64_t hostGap, sendAfter;
static uint64_t jobStart, jobEnd, lastMotion, stopAt, maxCycles, stopSent;
static char outLine[512];
static int outLen;
static long okCount, alarms, errors;

static uint64_t isrStart, isrTotal, stepStart, stepIsr, lineStart, lineIsr, planStart, planIsr;
static uint64_t isrMax, isrSum, isrN, stepMax, stepSum, stepN, tickMax, tickSum, tickN, lastIsr;
static uint64_t parseMax, parseSum, parseN, planMax, planSum, planN, lineMax, lineSum, lineN;
static uint64_t overruns, missed, idles, moveTicks, lateMax;
static int inMove, stepSinceIsr, parsed;
static uint16_t minSp = 0xFFFF, maxBrk;
static uint64_t isrHist[11];
static uint64_t cliStart, cliMax, debugFrom, debugTo, stepsAfterStop, lastStepAfterStop;

static void readLines(const char *path, lines_t *l) {
    FILE *f = fopen(path, "r");
    if (!f) { perror(path); exit(1); }
    char buf[512];
    l->v = NULL; l->n = 0;
    while (fgets(buf, sizeof buf, f)) {
        size_t n = strcspn(buf, "\r\n");
        buf[n] = 0;
        if (!n) continue;
        l->v = realloc(l->v, sizeof(char *) * (l->n + 1));
        l->v[l->n++] = strdup(buf);
    }
    fclose(f);
}

static void push(const char *s) { while (*s) { inq[inqHead++] = *s++; inqHead &= 0xFFFF; } }

static float readFloat(uint16_t addr) { float f; memcpy(&f, avr->data + addr, 4); return f; }

static double ms(uint64_t cycles) { return cycles * 1000.0 / HZ; }

static void sendNext(void) {
    lines_t *l = phase == 1 ? &setup : &job;
    if (phase != 1 && phase != 2) return;
    if (avr->cycle < sendAfter) return;
    while (nextLine < l->n) {
        int len = strlen(l->v[nextLine]) + 1;
        int count = inflightHead - inflightTail;
        if (phase == 1 || !buffered) { if (count > 0) return; }
        else if (inflightBytes + len > RING) return;
        if (phase == 2 && !jobStart) jobStart = avr->cycle;
        push(l->v[nextLine]); push("\n");
        inflight[inflightHead++ & 4095] = len;
        inflightBytes += len;
        nextLine++;
    }
}

static void onLine(void) {
    outLine[outLen] = 0;
    fprintf(logf, "%.3f %s\n", ms(avr->cycle) / 1000.0, outLine);
    if (debugFrom && avr->cycle >= debugFrom && avr->cycle <= debugTo) fprintf(stderr, "%.3f < %s\n", ms(avr->cycle), outLine);
    if (!strncmp(outLine, "ALARM", 5)) alarms++;
    if (!strncmp(outLine, "error", 5)) errors++;
    if (!strcmp(outLine, "ok")) {
        okCount++;
        if (phase == 0) { phase = 1; nextLine = 0; }
        else if (inflightHead != inflightTail) inflightBytes -= inflight[inflightTail++ & 4095];
        if (phase == 2) sendAfter = avr->cycle + hostGap;
        if (phase == 1 && nextLine >= setup.n && inflightHead == inflightTail) { phase = 2; nextLine = 0; }
        if (phase == 2 && nextLine >= job.n && inflightHead == inflightTail) phase = 3;
    }
    outLen = 0;
    sendNext();
}

static void uartOut(struct avr_irq_t *irq, uint32_t value, void *param) {
    char c = value;
    if (c == '\n') onLine();
    else if (c != '\r' && outLen < (int)sizeof outLine - 1) outLine[outLen++] = c;
}

static void onXon(struct avr_irq_t *irq, uint32_t value, void *param) { xon = 1; }
static void onXoff(struct avr_irq_t *irq, uint32_t value, void *param) { xon = 0; }

static void maxInto(uint64_t *max, uint64_t *sum, uint64_t *n, uint64_t v) {
    if (v > *max) *max = v;
    *sum += v; (*n)++;
}

static void mark(struct avr_t *a, avr_io_addr_t addr, uint8_t v, void *param) {
    a->data[addr] = v;
    uint64_t now = a->cycle;
    int counting = phase >= 2 && jobStart;
    uint16_t brk = a->data[brkAddr] | (a->data[brkAddr + 1] << 8);
    if (brk > maxBrk) maxBrk = brk;
    if (debugFrom && now >= debugFrom && now <= debugTo && v != ISR_START && v != ISR_END)
        fprintf(stderr, "%.3f mark %d\n", ms(now), v);
    switch (v) {
    case ISR_START:
        isrStart = now;
        if (counting && inMove && !stepSinceIsr && lastIsr) missed++;
        if (counting && inMove) moveTicks++;
        stepSinceIsr = 0;
        lastIsr = now;
        break;
    case ISR_END: {
        uint64_t c = now - isrStart;
        isrTotal += c;
        if (counting) { maxInto(&isrMax, &isrSum, &isrN, c); isrHist[c * 10 / TICK_CYCLES > 10 ? 10 : c * 10 / TICK_CYCLES]++; }
        break;
    }
    case STEP_START: stepStart = now; stepIsr = isrTotal; break;
    case STEP_END: {
        uint64_t c = now - stepStart - (isrTotal - stepIsr);
        uint64_t late = now - lastIsr;
        stepSinceIsr = 1;
        lastMotion = now;
        if (stopSent) stepsAfterStop++, lastStepAfterStop = now - stopSent;
        if (counting) {
            maxInto(&stepMax, &stepSum, &stepN, c);
            if (late > lateMax) lateMax = late;
        }
        if (jobStart) fprintf(tracef, "%llu,%.5f,%.5f,%.5f,s\n", (unsigned long long)now, readFloat(traceAddr),
                readFloat(traceAddr + 4), readFloat(traceAddr + 8));
        break;
    }
    case LINE_START: lineStart = now; lineIsr = isrTotal; parsed = 0; break;
    case MOVE_START:
        if (!parsed && counting) maxInto(&parseMax, &parseSum, &parseN, now - lineStart - (isrTotal - lineIsr));
        parsed = 1;
        inMove++;
        break;
    case LINE_END:
        if (!parsed && counting) maxInto(&lineMax, &lineSum, &lineN, now - lineStart - (isrTotal - lineIsr));
        break;
    case MOVE_END:
        if (inMove) inMove--;
        stepSinceIsr = 1;
        lastMotion = now;
        if (jobStart) fprintf(tracef, "%llu,%.5f,%.5f,%.5f,e\n", (unsigned long long)now, readFloat(traceAddr),
                readFloat(traceAddr + 4), readFloat(traceAddr + 8));
        break;
    case PLAN_START: planStart = now; planIsr = isrTotal; break;
    case PLAN_END:
        if (counting) maxInto(&planMax, &planSum, &planN, now - planStart - (isrTotal - planIsr));
        break;
    case TICK_OVERRUN: if (counting) overruns++; break;
    case IDLE:
        lastMotion = now;
        if (counting) idles++;
        if (jobStart) fprintf(tracef, "%llu,%.5f,%.5f,%.5f,i\n", (unsigned long long)now, readFloat(traceAddr),
                readFloat(traceAddr + 4), readFloat(traceAddr + 8));
        break;
    }
}

int main(int argc, char **argv) {
    if (argc < 7) { fprintf(stderr, "usage: see header\n"); return 2; }
    traceAddr = strtoul(argv[2], NULL, 16) & 0xFFFF;
    brkAddr = strtoul(argv[3], NULL, 16) & 0xFFFF;
    readLines(argv[4], &setup);
    readLines(argv[5], &job);
    buffered = argc > 7 && !strcmp(argv[7], "buffered");
    double stopS = argc > 8 ? atof(argv[8]) : 0;
    maxCycles = (argc > 9 ? atof(argv[9]) : 3600) * HZ;
    if (getenv("HOST_GAP_MS")) hostGap = atof(getenv("HOST_GAP_MS")) * HZ / 1000;
    if (getenv("DEBUG_FROM")) debugFrom = atof(getenv("DEBUG_FROM")) * HZ, debugTo = atof(getenv("DEBUG_TO")) * HZ;

    char path[1024];
    snprintf(path, sizeof path, "%s.log", argv[6]); logf = fopen(path, "w");
    snprintf(path, sizeof path, "%s.trace.csv", argv[6]); tracef = fopen(path, "w");

    elf_firmware_t fw = {0};
    if (elf_read_firmware(argv[1], &fw)) { fprintf(stderr, "cannot read %s\n", argv[1]); return 1; }
    strcpy(fw.mmcu, "atmega2560");
    fw.frequency = HZ;
    avr = avr_make_mcu_by_name(fw.mmcu);
    avr_init(avr);
    avr_load_firmware(avr, &fw);

    uint32_t flags = 0;
    avr_ioctl(avr, AVR_IOCTL_UART_SET_FLAGS('0'), &flags);
    uartIn = avr_io_getirq(avr, AVR_IOCTL_UART_GETIRQ('0'), UART_IRQ_INPUT);
    avr_irq_register_notify(avr_io_getirq(avr, AVR_IOCTL_UART_GETIRQ('0'), UART_IRQ_OUTPUT), uartOut, NULL);
    avr_irq_register_notify(avr_io_getirq(avr, AVR_IOCTL_UART_GETIRQ('0'), UART_IRQ_OUT_XON), onXon, NULL);
    avr_irq_register_notify(avr_io_getirq(avr, AVR_IOCTL_UART_GETIRQ('0'), UART_IRQ_OUT_XOFF), onXoff, NULL);
    avr_register_io_write(avr, GPIOR0, mark, NULL);

    int state = cpu_Running;
    while (state != cpu_Done && state != cpu_Crashed && phase != 4 && avr->cycle < maxCycles) {
        state = avr_run(avr);
        uint16_t sp = avr->data[R_SPL] | (avr->data[R_SPH] << 8);
        if (sp < minSp && avr->cycle > 1000) minSp = sp;
        if (!avr->sreg[S_I]) { if (!cliStart) cliStart = avr->cycle; }
        else if (cliStart) {
            if (jobStart && !jobEnd && avr->cycle - cliStart > cliMax) cliMax = avr->cycle - cliStart;
            cliStart = 0;
        }
        if (sendAfter && avr->cycle >= sendAfter) { sendAfter = 0; sendNext(); }
        while (xon && inqTail != inqHead) { avr_raise_irq(uartIn, inq[inqTail++]); inqTail &= 0xFFFF; }
        if (stopS > 0 && jobStart && !stopSent && avr->cycle >= jobStart + stopS * HZ) {
            stopSent = avr->cycle;
            inqHead = inqTail = 0;
            avr_raise_irq(uartIn, '!');
            fprintf(logf, "%.3f >>> !\n", ms(avr->cycle) / 1000.0);
            phase = 3;
        }
        if (phase == 3 && avr->cycle > lastMotion + HZ && (!stopSent || avr->cycle > stopSent + 2 * HZ)) {
            jobEnd = lastMotion;
            phase = 4;
        }
    }

    printf("state %d, simulated %.2f s, job lines sent %d/%d, oks %ld, alarms %ld, errors %ld\n", state,
           ms(avr->cycle) / 1000, nextLine, job.n, okCount, alarms, errors);
    printf("job time %.2f s%s\n", ms(jobEnd - jobStart) / 1000, stopSent ? " (stopped with !)" : "");
    if (stopSent)
        printf("after !: %llu setpoint updates, the last %.3f ms after it\n", (unsigned long long)stepsAfterStop,
               ms(lastStepAfterStop));
    printf("isr (pid%s) ms: mean %.3f max %.3f  (%llu ticks)\n", stepN && isrMax > stepMax ? " + executor" : "",
           isrN ? ms(isrSum / isrN) : 0, ms(isrMax), (unsigned long long)isrN);
    printf("motion step ms: mean %.3f max %.3f  (%llu steps)\n", stepN ? ms(stepSum / stepN) : 0, ms(stepMax),
           (unsigned long long)stepN);
    printf("step end after tick start ms: max %.3f\n", ms(lateMax));
    printf("parse to move ms: mean %.3f max %.3f (%llu)\n", parseN ? ms(parseSum / parseN) : 0, ms(parseMax),
           (unsigned long long)parseN);
    printf("non-move line ms: mean %.3f max %.3f (%llu)\n", lineN ? ms(lineSum / lineN) : 0, ms(lineMax),
           (unsigned long long)lineN);
    printf("plan ms: mean %.3f max %.3f (%llu)\n", planN ? ms(planSum / planN) : 0, ms(planMax),
           (unsigned long long)planN);
    printf("ticks in moves %llu, missed %llu, overruns %llu, idle events %llu\n", (unsigned long long)moveTicks,
           (unsigned long long)missed, (unsigned long long)overruns, (unsigned long long)idles);
    printf("longest stretch with interrupts off ms: %.3f (the UART overruns past ~0.52 ms of 57600 baud input)\n",
           ms(cliMax));
    printf("isr histogram (%% of tick, 10%% bins):");
    for (int i = 0; i < 11; i++) printf(" %llu", (unsigned long long)isrHist[i]);
    printf("\nmin SP 0x%04x, max heap end 0x%04x, stack+heap free margin %d bytes\n", minSp, maxBrk,
           (int)minSp - (int)maxBrk);
    fclose(logf); fclose(tracef);
    return 0;
}
