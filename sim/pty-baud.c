// Loaded into a host with DYLD_INSERT_LIBRARIES so it can open bridge.sh's pty as a serial port: macOS ptys
// refuse the IOSSIOSPEED baud ioctl that serialport-rs sends, so the baud goes into the pty's termios for the bridge.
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
    if (!result || errno != ENOTTY || request != IOSSIOSPEED) return result;
    struct termios t;
    tcgetattr(fd, &t);
    cfsetspeed(&t, *(speed_t *)arg);
    return tcsetattr(fd, TCSANOW, &t);
}

__attribute__((used, section("__DATA,__interpose"))) static struct { const void *with, *instead; } interpose[] = {
    { (const void *)ptyIoctl, (const void *)ioctl },
};
