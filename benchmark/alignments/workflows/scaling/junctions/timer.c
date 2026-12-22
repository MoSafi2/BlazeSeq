#include <stdio.h>
#include <time.h>
#include <stdlib.h>

static long ns(clockid_t clock) {
    struct timespec t;
    if (clock_gettime(clock, &t)) abort();
    return t.tv_sec * 1000000000L + t.tv_nsec;
}
void stamp(void) {
    fprintf(stderr, "stamp %ld %ld %ld\n", ns(CLOCK_MONOTONIC),
            ns(CLOCK_THREAD_CPUTIME_ID), ns(CLOCK_PROCESS_CPUTIME_ID));
}
