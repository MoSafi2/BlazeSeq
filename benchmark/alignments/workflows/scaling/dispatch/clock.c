#include <stdio.h>
#include <stdlib.h>
#include <time.h>
static long start;
static long now(void) {
  struct timespec t;
  if (clock_gettime(CLOCK_MONOTONIC, &t))
    abort();
  return t.tv_sec * 1000000000L + t.tv_nsec;
}
void begin_open(void) { start = now(); }
void first_record(void) { fprintf(stderr, "first %ld\n", now() - start); }
