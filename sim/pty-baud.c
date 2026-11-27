// Loaded into a host with DYLD_INSERT_LIBRARIES so it can open bridge.sh's pty as a serial port: macOS ptys
// refuse the IOSSIOSPEED baud ioctl that serialport-rs sends, so the baud goes into the pty's termios for the bridge.
// Dropping DTR sets the output speed to 0 (termios' hang-up), which the bridge takes as the Mega's reset.
#include <errno.h>
#include <stdarg.h>
#include <sys/ioctl.h>
#include <termios.h>

#define IOSSIOSPEED 0x80045402UL

static int ptyIoctl(int fd, unsigned long request, ...) {
    va_list ap;
    va_start(ap, request);
    void *arg = va_arg(ap, void *);
    va_end(ap);
    int result = ioctl(fd, request, arg);
    int dtr = (request == TIOCMBIC || request == TIOCMBIS) && (*(int *)arg & TIOCM_DTR);
    if (!result || errno != ENOTTY || (request != IOSSIOSPEED && !dtr)) return result;
    static speed_t speed;
    struct termios t;
    tcgetattr(fd, &t);
    if (request == IOSSIOSPEED) speed = *(speed_t *)arg;
    cfsetspeed(&t, request == TIOCMBIC ? 0 : speed);
    return tcsetattr(fd, TCSANOW, &t);
}

__attribute__((used, section("__DATA,__interpose"))) static struct { const void *with, *instead; } interpose[] = {
    { (const void *)ptyIoctl, (const void *)ioctl },
};
