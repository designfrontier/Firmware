// Loaded into a host with DYLD_INSERT_LIBRARIES so it can open bridge.sh's pty as a serial port: macOS ptys
// refuse the IOSSIOSPEED baud ioctl that serialport-rs sends, and the baud means nothing on a pty anyway.
#include <errno.h>
#include <stdarg.h>
#include <sys/ioctl.h>

#define IOSSIOSPEED 0x80045402UL

static int ptyIoctl(int fd, unsigned long request, ...) {
    va_list ap;
    va_start(ap, request);
    void *arg = va_arg(ap, void *);
    va_end(ap);
    int result = ioctl(fd, request, arg);
    return result && errno == ENOTTY && request == IOSSIOSPEED ? 0 : result;
}

__attribute__((used, section("__DATA,__interpose"))) static struct { const void *with, *instead; } interpose[] = {
    { (const void *)ptyIoctl, (const void *)ioctl },
};
