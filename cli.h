#ifndef CYCLIC_SEARCH_CLI_H
#define CYCLIC_SEARCH_CLI_H

#include <stdint.h>

uint64_t number(const char *arg, uint64_t min, uint64_t max, const char *name);

/* Zero means the CPUs available to the calling thread. max must be positive. */
unsigned job_count(unsigned requested, unsigned max);

/* Callback id belongs to [0,jobs). The caller handles id zero. All started
 * workers are joined before return, even on pthread_create failure. */
typedef void worker_fn(void *context, unsigned id, unsigned count);
int parallel(unsigned jobs, worker_fn *run, void *context);

#endif
