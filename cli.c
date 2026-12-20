#define _GNU_SOURCE
#include "cli.h"

#include <errno.h>
#include <inttypes.h>
#include <pthread.h>
#include <sched.h>
#include <unistd.h>
#include <stdio.h>
#include <stdlib.h>

uint64_t number(const char *arg, uint64_t min, uint64_t max, const char *name)
{
    char *end;
    int base = arg[0] == '0' && (arg[1] == 'x' || arg[1] == 'X') ? 16 : 10;
    errno = 0;
    uintmax_t value = strtoumax(arg, &end, base);
    if (*arg < '0' || *arg > '9' || errno || *end || value < min || value > max) {
        fprintf(stderr, "%s must be in [%" PRIu64 ", %" PRIu64 "], got '%s'\n",
                name, min, max, arg);
        exit(2);
    }
    return (uint64_t)value;
}

unsigned job_count(unsigned requested, unsigned max)
{
    if (!requested) {
        long online = sysconf(_SC_NPROCESSORS_ONLN);
        requested = online > 0 ? (unsigned)online : 1;
#ifdef __linux__
        cpu_set_t allowed;
        if (sched_getaffinity(0, sizeof allowed, &allowed) == 0) {
            int n = CPU_COUNT(&allowed);
            if (n > 0)
                requested = (unsigned)n;
        }
#endif
    }
    return requested < max ? requested : max;
}

struct launch {
    worker_fn *run;
    void *context;
    unsigned id;
    unsigned count;
    pthread_t thread;
};

static void *start(void *argument)
{
    const struct launch *job = argument;
    job->run(job->context, job->id, job->count);
    return NULL;
}

int parallel(unsigned jobs, worker_fn *run, void *context)
{
    if (!jobs)
        return EINVAL;
    if (jobs == 1) {
        run(context, 0, 1);
        return 0;
    }
    struct launch *threads = calloc(jobs - 1, sizeof *threads);
    if (!threads)
        return ENOMEM;
    int error = 0;
    unsigned started = 0;
    for (unsigned id = 1; id < jobs; id++) {
        struct launch *job = &threads[started];
        *job = (struct launch){.run = run, .context = context, .id = id, .count = jobs};
        error = pthread_create(&job->thread, NULL, start, job);
        if (error)
            break;
        started++;
    }
    if (!error)
        run(context, 0, jobs);
    while (started) {
        /* Only this caller joins the distinct joinable threads above. A
         * join error leaves the lifetime of the borrowed context unknown. */
        if (pthread_join(threads[--started].thread, NULL))
            abort();
    }
    free(threads);
    return error;
}
