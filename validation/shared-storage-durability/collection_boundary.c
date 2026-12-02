/* Park the fixture on either side of one collection filesystem operation. */
#define _GNU_SOURCE
#include <fcntl.h>
#include <stdlib.h>
#include <string.h>
#include <sys/syscall.h>
#include <unistd.h>

static int at_boundary(const char *path, const char *call, const char *moment) {
    const char *expected = getenv("RNAA_CRASH_PATH");
    const char *name = getenv("RNAA_CRASH_CALL");
    const char *when = getenv("RNAA_CRASH_MOMENT");
    return expected && name && when && strcmp(path, expected) == 0 &&
           strcmp(call, name) == 0 && strcmp(moment, when) == 0;
}

static void park(void) {
    const char ready[] = "RNAA-COLLECTION-READY\n";
    if (write(STDOUT_FILENO, ready, sizeof(ready) - 1) != sizeof(ready) - 1) {
        _exit(70);
    }
    for (;;) pause();
}

int renameat2(int source_dir, const char *source, int target_dir, const char *target,
              unsigned int flags) {
    if (at_boundary(source, "renameat2", "before")) park();
    const int result = (int)syscall(SYS_renameat2, source_dir, source, target_dir, target, flags);
    if (result == 0 && at_boundary(source, "renameat2", "after")) park();
    return result;
}

int unlinkat(int directory, const char *path, int flags) {
    if (at_boundary(path, "unlinkat", "before")) park();
    const int result = (int)syscall(SYS_unlinkat, directory, path, flags);
    if (result == 0 && at_boundary(path, "unlinkat", "after")) park();
    return result;
}

int unlink(const char *path) {
    return unlinkat(AT_FDCWD, path, 0);
}
