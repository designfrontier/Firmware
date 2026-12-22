// Runs the firmware ELF in simavr as an ATmega2560 at 16 MHz, streams gcode over UART0 like a host
// would, and records the cycle counts between the SIM_MARK probes written to GPIOR0 (see Sim.h).
//
// usage: harness <firmware.elf> <simTrace addr> <__brkval addr> <setup.gcode> <job.gcode> <out prefix>
//        [wait|buffered] [stop-after-seconds] [max-seconds]
// env: NUMBERED, FAULT, RESET_AT (s into the job) are described where they are read.
// env: HOLD_AT (s into the job) sends the feed hold byte; RESUME_AFTER (s after it) sends ~.
// env: HOST_GAP_MS waits that long after each ok before sending; DEBUG_FROM/DEBUG_TO (s) print probes.
// env: PROFILE=<path> writes the job's cycles per program address, in a line, between lines and in the timer tick (see profile.py).
// env: BRIDGE=1 ignores the gcode files and serves UART0 on a pty in real time instead (see bridge.sh).

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <simavr/sim_avr.h>
#include <simavr/sim_elf.h>
#include <simavr/avr_uart.h>
#include <simavr/sim_irq.h>
#include <simavr/avr_eeprom.h>
#include <fcntl.h>
#include <poll.h>
#include <signal.h>
#include <sys/stat.h>
#include <sys/time.h>
#include <termios.h>
#include <unistd.h>
#include <util.h>

#define HZ 16000000ULL
#define TICK_CYCLES 160000ULL
#define RING 127
#define GPIOR0 0x3E

enum { ISR_START = 1, ISR_END, STEP_START, STEP_END, LINE_START, LINE_END, MOVE_START, MOVE_END,
       TICK_OVERRUN, IDLE, PLAN_START, PLAN_END, PEAKS };

typedef struct { char **v; int n; } lines_t;

static avr_t *avr;
static uint16_t traceAddr, brkAddr;
static FILE *logf, *tracef, *chainsf, *peaksf;
static avr_irq_t *uartIn;
static int xon = 1;

static unsigned char inq[1 << 16];
static int inqHead, inqTail;

static lines_t setup, job;
static int phase;              // 0 boot, 1 setup, 2 job, 3 draining after job, 4 done
static int nextLine, inflight[4096], inflightNumber[4096], inflightHead, inflightTail, inflightBytes;
// NUMBERED=1 sends job lines as N<n> <line>*<xor>; FAULT=<kind>:<n> breaks line n: drop, drop2, corrupt, merge, dupok, burst (see sendNext, onLine).
static int numbered, faultLine, faultDone;
static char faultKind[16];
static long resends, duplicates;
static int staleUpTo, lastAcked;
static uint64_t lastReply, lastIdleReport;
static long timeouts;
static double resetS, holdS, resumeS;
static uint64_t holdSent, resumeSent;
static int resumeOks;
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

// Bridge mode: the pty's master, the fault control FIFO, and the faults armed on it.
static int bridge, pty = -1, ptyOpen, ctl = -1, dropLines, corruptLines, dropOks, dropResend, resendOf;
static char hostLine[512], ctlLine[256];
static int hostLen, ctlLen;
static volatile sig_atomic_t quit;
static uint64_t cycleBase, nextPoll;  // cycles before the last reset, which zeroes avr->cycle
static void onSignal(int sig) { quit = 1; }
static uint64_t profMain[0x20000], profTick[0x20000], profLine[0x20000];
static int inTick, inLine;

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
static double secs(void) { return (cycleBase + avr->cycle) / (double)HZ; }
static double lastReset = -1, bootHold;
static double wall(void) { struct timeval t; gettimeofday(&t, NULL); return t.tv_sec + t.tv_usec / 1e6; }
static void resetMega(void) {
    inqHead = inqTail = 0; cycleBase += avr->cycle; nextPoll = 0; avr_reset(avr); lastReset = secs();
    if (bridge) bootHold = wall() + 1;  // the Mega's bootloader waits about a second before the firmware starts
}

static void sendNext(void) {
    lines_t *l = phase == 1 ? &setup : &job;
    if (phase != 1 && phase != 2) return;
    if (avr->cycle < sendAfter) return;
    while (nextLine < l->n) {
        int len = strlen(l->v[nextLine]) + 1;
        int count = inflightHead - inflightTail;
        if (phase == 1 || !buffered) { if (count > 0) return; }
        else if (!numbered && inflightBytes + len > RING) return;
        if (phase == 2 && !jobStart) jobStart = lastReply = avr->cycle;
        char text[600];
        strcpy(text, l->v[nextLine]);
        int number = phase == 2 && numbered ? nextLine + 1 : 0;
        if (number) {
            unsigned char sum = 0;
            snprintf(text, sizeof text, "N%d %s", number, l->v[nextLine]);
            for (char *c = text; *c; c++) sum ^= *c;
            snprintf(text + strlen(text), 8, "*%d", sum);
            len = strlen(text) + 1;
            if (inflightTail - staleUpTo < 0) { if (inflightHead != staleUpTo) return; }  // one line while recovering
            else if (inflightBytes + len > RING && count > 0) return;
        }
        int fault = number && number == faultLine && strcmp(faultKind, "dupok") && faultDone < (strcmp(faultKind, "drop2") ? 1 : 2);
        if (fault) faultDone++;
        if (fault && !strcmp(faultKind, "corrupt")) { char *d = strpbrk(strchr(text, ' '), "0123456789"); *d = *d == '9' ? '8' : *d + 1; }
        if (!(fault && !strncmp(faultKind, "drop", 4))) { push(text); if (!(fault && !strcmp(faultKind, "merge"))) push("\n"); }
        inflightNumber[inflightHead & 4095] = number;
        inflight[inflightHead++ & 4095] = len;
        inflightBytes += len;
        nextLine++;
        if (fault && !strcmp(faultKind, "burst")) nextLine = nextLine > 40 ? nextLine - 40 : 0;
    }
}

// A host at another baud than the firmware's UBRR0 gets garbage (here, no newlines) and sends it.
static int baudMismatch(void) {
    struct termios t;
    if (tcgetattr(pty, &t)) return 0;
    double host = cfgetospeed(&t), ubrr = avr->data[0xC4] | (avr->data[0xC5] & 0x0F) << 8;
    double firmware = HZ / ((avr->data[0xC0] & 2 ? 8 : 16) * (ubrr + 1));
    int mismatch = host > 0 && (host > firmware ? host - firmware : firmware - host) > firmware * 0.05;
    static int was;
    if (mismatch != was) fprintf(logf, "%.3f !!! host at %.0f baud, firmware at %.0f%s\n", secs(), host, firmware, mismatch ? ": garbage" : "");
    return was = mismatch;
}

// pty-baud.dylib sets the speed to 0 while the host holds DTR low; its falling edge resets the Mega, as on a real
// board, unless the port's opening just did.
static void watchDtr(void) {
    static int low;
    struct termios t;
    if (tcgetattr(pty, &t)) return;
    int now = cfgetospeed(&t) == 0;
    if (now && !low && secs() - lastReset > 0.1 && !getenv("NORESET")) {
        fprintf(logf, "%.3f !!! DTR dropped, reset\n", secs());
        resetMega();
    }
    low = now;
}

static void bridgeOut(void) {
    if (dropOks && !strncmp(outLine, "ok N", 4)) { dropOks--; fprintf(logf, "%.3f !!! dropped %s\n", secs(), outLine); return; }
    if (dropResend && !strncmp(outLine, "rs N", 4)) { dropResend = 0; resendOf = atoi(outLine + 4); }
    if (!ptyOpen) return;
    char buf[520];
    int n = snprintf(buf, sizeof buf, "%s\r\n", outLine);
    if (baudMismatch()) for (int i = 0; i < n; i++) buf[i] |= 0xF0;
    (void)!write(pty, buf, n);
}

static void onLine(void) {
    outLine[outLen] = 0;
    fprintf(logf, "%.3f %s\n", secs(), outLine);
    if (bridge) { bridgeOut(); outLen = 0; return; }
    if (debugFrom && avr->cycle >= debugFrom && avr->cycle <= debugTo) fprintf(stderr, "%.3f < %s\n", ms(avr->cycle), outLine);
    if (!strncmp(outLine, "ALARM", 5)) alarms++;
    if (!strncmp(outLine, "error", 5)) errors++;
    if (!strcmp(outLine, "ok")) {
        okCount++;
        if (phase == 0) { phase = 1; nextLine = 0; }
        else if (resumeOks) resumeOks--;
        else if (inflightHead != inflightTail) inflightBytes -= inflight[inflightTail++ & 4095];
        if (phase == 2) sendAfter = avr->cycle + hostGap;
        if (phase == 1 && nextLine >= setup.n && inflightHead == inflightTail) { phase = 2; nextLine = 0; }
        if (phase == 2 && nextLine >= job.n && inflightHead == inflightTail) phase = 3;
    }
    int space = -1, queued = -1;
    if (!strncmp(outLine, "[PE:", 4) && sscanf(outLine, "[PE:%*[^,],%*[^,],%d,%*[^,],%*[^,],%*d,%d]", &space, &queued) == 2
        && space == RING && queued < 15)
        lastIdleReport = avr->cycle;
    if (numbered && phase == 2 && (!strncmp(outLine, "ok N", 4) || !strncmp(outLine, "rs N", 4))) lastReply = avr->cycle;
    if (numbered && phase == 2 && !strncmp(outLine, "ok N", 4)) {
        int n = atoi(outLine + 4);
        if (n > lastAcked) lastAcked = n;
        okCount++;
        if (!strcmp(faultKind, "dupok") && n == faultLine && faultDone == 0) {
            faultDone = 1;
            nextLine = n - 1;  // the ok was lost: the host times out and sends the line again
        } else {
            int at = inflightTail - staleUpTo < 0 ? staleUpTo : inflightTail;
            while (at != inflightHead && inflightNumber[at & 4095] != n) at++;
            if (at != inflightHead) while (inflightTail != at + 1) inflightBytes -= inflight[inflightTail++ & 4095];
            else duplicates++;
        }
        if (nextLine >= job.n && inflightHead == inflightTail) phase = 3;
    }
    if (numbered && phase == 2 && !strncmp(outLine, "rs N", 4)) {
        resends++;
        nextLine = atoi(outLine + 4) - 1;
        staleUpTo = inflightHead;  // PROTOCOL.md: copies sent before rs count until the next ok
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
        inTick = 1;
        isrStart = now;
        if (counting && inMove && !stepSinceIsr && lastIsr) missed++;
        if (counting && inMove) moveTicks++;
        stepSinceIsr = 0;
        lastIsr = now;
        break;
    case ISR_END: {
        inTick = 0;
        uint64_t c = now - isrStart;
        isrTotal += c;
        if (counting) { maxInto(&isrMax, &isrSum, &isrN, c); isrHist[c * 10 / TICK_CYCLES > 10 ? 10 : c * 10 / TICK_CYCLES]++; }
        if (jobStart) {
            fprintf(chainsf, "%llu", (unsigned long long)now);
            for (int i = 0; i < 8; i++) fprintf(chainsf, ",%.5f", readFloat(traceAddr + 12 + 4 * i));
            fputc('\n', chainsf);
        }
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
    case LINE_START: inLine = 1; lineStart = now; lineIsr = isrTotal; parsed = 0; break;
    case MOVE_START:
        inLine = 0;
        if (!parsed && counting) maxInto(&parseMax, &parseSum, &parseN, now - lineStart - (isrTotal - lineIsr));
        parsed = 1;
        inMove++;
        break;
    case LINE_END:
        inLine = 0;
        if (!parsed && counting) maxInto(&lineMax, &lineSum, &lineN, now - lineStart - (isrTotal - lineIsr));
        break;
    case MOVE_END:
        inLine = 1;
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
    case PEAKS: fprintf(peaksf, "%llu\n", (unsigned long long)now); break;
    case IDLE:
        lastMotion = now;
        if (counting) idles++;
        if (jobStart) fprintf(tracef, "%llu,%.5f,%.5f,%.5f,i\n", (unsigned long long)now, readFloat(traceAddr),
                readFloat(traceAddr + 4), readFloat(traceAddr + 8));
        break;
    }
}

// A whole line from the host: it goes to the UART unless a fault drops or corrupts it.
static void hostLineDone(void) {
    hostLine[hostLen] = 0;
    hostLen = 0;
    char *why = NULL;
    int numberedLine = hostLine[0] == 'N';
    if (numberedLine && resendOf && atoi(hostLine + 1) == resendOf) { why = "dropped resend"; resendOf = 0; }
    else if ((numberedLine || hostLine[0] == 'G') && dropLines) { why = "dropped"; dropLines--; }
    else if (numberedLine && corruptLines) {
        char *d = strpbrk(strchr(hostLine, ' ') ? strchr(hostLine, ' ') : hostLine, "0123456789");
        if (d) { *d = *d == '9' ? '8' : *d + 1; why = "corrupted to"; corruptLines--; }
    }
    fprintf(logf, "%.3f > %s%s%s\n", secs(), why ? why : "", why ? " " : "", hostLine);
    if (why && strcmp(why, "corrupted to")) return;
    push(hostLine);
    push("\n");
}

static void control(const char *cmd) {
    fprintf(logf, "%.3f !!! %s\n", secs(), cmd);
    if (!strcmp(cmd, "drop")) dropLines++;
    else if (!strcmp(cmd, "corrupt")) corruptLines++;
    else if (!strcmp(cmd, "dropok")) dropOks++;
    else if (!strcmp(cmd, "droprs")) dropLines++, dropResend = 1;
    else if (!strcmp(cmd, "reset")) resetMega();
    else if (!strncmp(cmd, "trace ", 6)) { fclose(tracef); tracef = fopen(cmd + 6, "w"); }
}

// Every 0.1 ms of simulated time: keep to the wall clock, move host bytes in, read faults, see the port open.
static void bridgePoll(void) {
    static double start;
    struct timeval now;
    gettimeofday(&now, NULL);
    double wall = now.tv_sec + now.tv_usec / 1e6;
    if (!start) start = wall;
    double ahead = secs() - (wall - start);
    if (ahead > 0.002) usleep(ahead * 1e6);
    if (ahead < -0.05) start += -ahead;  // fell behind (load, sleep): carry on in real time
    struct pollfd p = { .fd = pty, .events = POLLIN };
    poll(&p, 1, 0);
    int open = !(p.revents & POLLHUP);
    if (open && !ptyOpen) {
        struct termios t;  // the slave's last close restored echo
        tcgetattr(pty, &t);
        cfmakeraw(&t);
        tcsetattr(pty, TCSANOW, &t);
        hostLen = 0;
        fprintf(logf, "%.3f !!! port opened%s\n", secs(), getenv("NORESET") ? "" : ", reset");
        if (!getenv("NORESET")) resetMega();  // as DTR does
    }
    ptyOpen = open;
    if (open) watchDtr();
    char buf[256];
    int n = open && (p.revents & POLLIN) ? read(pty, buf, sizeof buf) : 0;
    if (n > 0 && baudMismatch()) n = 0;
    for (int i = 0; i < n; i++) {
        char c = buf[i];
        if (strchr("!~?`\x18", c)) {
            unsigned char one[2] = { c, 0 };
            push((char *)one);
            fprintf(logf, "%.3f > %c (realtime)\n", secs(), c == 0x18 ? '^' : c);
        } else if (c == '\n') hostLineDone();
        else if (hostLen < (int)sizeof hostLine - 1) hostLine[hostLen++] = c;
    }
    n = read(ctl, buf, sizeof buf);
    for (int i = 0; i < n; i++) {
        if (buf[i] == '\n') { ctlLine[ctlLen] = 0; ctlLen = 0; control(ctlLine); }
        else if (ctlLen < (int)sizeof ctlLine - 1) ctlLine[ctlLen++] = buf[i];
    }
    fflush(logf);
}

static void bridgeOpen(const char *prefix) {
    int slave;
    char name[128], path[1024];
    if (openpty(&pty, &slave, name, NULL, NULL)) { perror("openpty"); exit(1); }
    struct termios t;
    tcgetattr(slave, &t);
    cfmakeraw(&t);
    tcsetattr(slave, TCSANOW, &t);
    close(slave);
    fcntl(pty, F_SETFL, O_NONBLOCK);
    snprintf(path, sizeof path, "%s.ctl", prefix);
    unlink(path);
    mkfifo(path, 0600);
    ctl = open(path, O_RDONLY | O_NONBLOCK);
    open(path, O_WRONLY);  // keeps the FIFO from reading as closed between writers
    snprintf(path, sizeof path, "%s.pty", prefix);
    FILE *f = fopen(path, "w");
    fprintf(f, "%s\n", name);
    fclose(f);
    printf("serving UART0 on %s, faults to %s.ctl\n", name, prefix);
    fflush(stdout);
    signal(SIGINT, onSignal);
    signal(SIGTERM, onSignal);
    jobStart = 1;
    phase = 2;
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
    numbered = getenv("NUMBERED") != NULL;
    resetS = getenv("RESET_AT") ? atof(getenv("RESET_AT")) : 0;
    holdS = getenv("HOLD_AT") ? atof(getenv("HOLD_AT")) : 0;
    resumeS = getenv("RESUME_AFTER") ? atof(getenv("RESUME_AFTER")) : 0;
    if (getenv("FAULT")) sscanf(getenv("FAULT"), "%15[^:]:%d", faultKind, &faultLine);
    if (getenv("HOST_GAP_MS")) hostGap = atof(getenv("HOST_GAP_MS")) * HZ / 1000;
    bridge = getenv("BRIDGE") != NULL;
    if (bridge) maxCycles = UINT64_MAX;
    if (getenv("DEBUG_FROM")) debugFrom = atof(getenv("DEBUG_FROM")) * HZ, debugTo = atof(getenv("DEBUG_TO")) * HZ;

    char path[1024];
    snprintf(path, sizeof path, "%s.log", argv[6]); logf = fopen(path, "w");
    snprintf(path, sizeof path, "%s.trace.csv", argv[6]); tracef = fopen(path, "w");
    // Every tick: left setpoint, encoder, RPM request, then the same for right, then each attached (Sim.h SIM_CHAINS)
    snprintf(path, sizeof path, "%s.chains.csv", argv[6]); chainsf = fopen(path, "w");
    // The cycle of each [PE:] report's peak copy, one per report from boot
    snprintf(path, sizeof path, "%s.peaks.csv", argv[6]); peaksf = fopen(path, "w");

    elf_firmware_t fw = {0};
    if (elf_read_firmware(argv[1], &fw)) { fprintf(stderr, "cannot read %s\n", argv[1]); return 1; }
    strcpy(fw.mmcu, "atmega2560");
    fw.frequency = HZ;
    avr = avr_make_mcu_by_name(fw.mmcu);
    avr_init(avr);
    avr_load_firmware(avr, &fw);
    // EEPROM_IN/EEPROM_OUT load and save the 4 KB EEPROM, to boot one build on another's settings.
    static uint8_t eeprom[4096];
    avr_eeprom_desc_t ee = { .ee = eeprom, .offset = 0, .size = sizeof eeprom };
    FILE *eein = getenv("EEPROM_IN") ? fopen(getenv("EEPROM_IN"), "rb") : NULL;
    if (eein && fread(eeprom, 1, sizeof eeprom, eein) == sizeof eeprom) avr_ioctl(avr, AVR_IOCTL_EEPROM_SET, &ee);

    uint32_t flags = 0;
    avr_ioctl(avr, AVR_IOCTL_UART_SET_FLAGS('0'), &flags);
    uartIn = avr_io_getirq(avr, AVR_IOCTL_UART_GETIRQ('0'), UART_IRQ_INPUT);
    avr_irq_register_notify(avr_io_getirq(avr, AVR_IOCTL_UART_GETIRQ('0'), UART_IRQ_OUTPUT), uartOut, NULL);
    avr_irq_register_notify(avr_io_getirq(avr, AVR_IOCTL_UART_GETIRQ('0'), UART_IRQ_OUT_XON), onXon, NULL);
    avr_irq_register_notify(avr_io_getirq(avr, AVR_IOCTL_UART_GETIRQ('0'), UART_IRQ_OUT_XOFF), onXoff, NULL);
    avr_register_io_write(avr, GPIOR0, mark, NULL);

    if (bridge) bridgeOpen(argv[6]);
    const char *profile = getenv("PROFILE");
    int state = cpu_Running;
    while (state != cpu_Done && state != cpu_Crashed && phase != 4 && avr->cycle < maxCycles && !quit) {
        if (bridge && wall() < bootHold) { bridgePoll(); inqHead = inqTail = 0; usleep(500); continue; }
        avr_flashaddr_t pc = avr->pc;
        uint64_t before = avr->cycle;
        state = avr_run(avr);
        if (profile && jobStart && phase >= 2 && phase < 4) (inTick ? profTick : inLine ? profLine : profMain)[(pc >> 1) & 0x1FFFF] += avr->cycle - before;
        if (bridge && avr->cycle >= nextPoll) { nextPoll = avr->cycle + HZ / 10000; bridgePoll(); }
        uint16_t sp = avr->data[R_SPL] | (avr->data[R_SPH] << 8);
        if (sp < minSp && avr->cycle > 1000) minSp = sp;
        if (!avr->sreg[S_I]) { if (!cliStart) cliStart = avr->cycle; }
        else if (cliStart) {
            if (jobStart && !jobEnd && avr->cycle - cliStart > cliMax) cliMax = avr->cycle - cliStart;
            cliStart = 0;
        }
        if (sendAfter && avr->cycle >= sendAfter) { sendAfter = 0; sendNext(); }
        if (numbered && phase == 2 && inflightHead != inflightTail && lastIdleReport > lastReply + HZ
            && (!holdSent || resumeSent)) {
            timeouts++;  // a second without replies, and the ring empty and the queue not full: the rest was lost
            lastReply = avr->cycle;
            inflightTail = staleUpTo = inflightHead;
            inflightBytes = 0;
            nextLine = lastAcked;
            sendNext();
        }
        while (xon && inqTail != inqHead) { avr_raise_irq(uartIn, inq[inqTail++]); inqTail &= 0xFFFF; }
        if (stopS > 0 && jobStart && !stopSent && avr->cycle >= jobStart + stopS * HZ) {
            stopSent = avr->cycle;
            inqHead = inqTail = 0;
            avr_raise_irq(uartIn, '!');
            fprintf(logf, "%.3f >>> !\n", ms(avr->cycle) / 1000.0);
            phase = 3;
        }
        if (holdS > 0 && jobStart && !holdSent && !stopSent && avr->cycle >= jobStart + holdS * HZ) {
            holdSent = avr->cycle;
            avr_raise_irq(uartIn, 0x0B);
            fprintf(logf, "%.3f >>> hold at cycle %llu\n", ms(avr->cycle) / 1000.0, (unsigned long long)holdSent);
        }
        if (resumeS > 0 && holdSent && !resumeSent && !stopSent && avr->cycle >= holdSent + resumeS * HZ) {
            resumeSent = avr->cycle;
            resumeOks++;
            avr_raise_irq(uartIn, '~');
            avr_raise_irq(uartIn, '\n');
            fprintf(logf, "%.3f >>> ~ at cycle %llu\n", ms(avr->cycle) / 1000.0, (unsigned long long)resumeSent);
        }
        if (resetS > 0 && jobStart && !stopSent && avr->cycle >= jobStart + resetS * HZ) {
            stopSent = avr->cycle;  // counted like a stop: no setpoint may change after it
            inqHead = inqTail = 0;
            avr_reset(avr);
            fprintf(logf, "%.3f >>> power cycle\n", ms(avr->cycle) / 1000.0);
            phase = 3;
        }
        if (phase == 3 && avr->cycle > lastMotion + HZ && (!stopSent || avr->cycle > stopSent + 2 * HZ)) {
            jobEnd = lastMotion;
            phase = 4;
        }
    }

    printf("state %d, simulated %.2f s, job lines sent %d/%d, oks %ld, alarms %ld, errors %ld\n", state,
           ms(avr->cycle) / 1000, nextLine, job.n, okCount, alarms, errors);
    if (numbered) printf("rs replies %ld, host timeouts %ld, oks for lines no longer in flight %ld\n", resends, timeouts, duplicates);
    printf("job time %.2f s%s\n", ms(jobEnd - jobStart) / 1000, stopSent ? " (stopped with !)" : "");
    if (stopSent)
        printf("after %s: %llu setpoint updates, the last %.3f ms after it\n", resetS > 0 ? "power cycle" : "!", (unsigned long long)stepsAfterStop,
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
    printf("longest stretch with interrupts off ms: %.3f (the UART overruns past 3 bytes: 0.26 ms at 115200 baud)\n",
           ms(cliMax));
    printf("isr histogram (%% of tick, 10%% bins):");
    for (int i = 0; i < 11; i++) printf(" %llu", (unsigned long long)isrHist[i]);
    printf("\nmin SP 0x%04x, max heap end 0x%04x, stack+heap free margin %d bytes\n", minSp, maxBrk,
           (int)minSp - (int)maxBrk);
    if (profile) {
        FILE *pf = fopen(profile, "w");
        for (int i = 0; i < 0x20000; i++)
            if (profMain[i] || profTick[i] || profLine[i])
                fprintf(pf, "%x %llu %llu %llu\n", i * 2, (unsigned long long)profLine[i], (unsigned long long)profMain[i],
                        (unsigned long long)profTick[i]);
        fclose(pf);
    }
    if (getenv("EEPROM_OUT")) {
        avr_ioctl(avr, AVR_IOCTL_EEPROM_GET, &ee);
        FILE *eeout = fopen(getenv("EEPROM_OUT"), "wb");
        fwrite(ee.ee, 1, sizeof eeprom, eeout);
        fclose(eeout);
    }
    fclose(logf); fclose(tracef); fclose(chainsf); fclose(peaksf);
    return 0;
}
