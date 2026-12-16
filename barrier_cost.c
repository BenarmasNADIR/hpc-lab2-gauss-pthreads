/* Cost of one pthread_barrier_wait: P threads cross ITERS empty barriers,
 * the elapsed time divided by ITERS is the cost of one barrier.            */
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define ITERS 20000

static pthread_barrier_t bar;

static void *worker(void *arg)
{
    (void)arg;
    for (int i = 0; i < ITERS; i++) pthread_barrier_wait(&bar);
    return NULL;
}

int main(void)
{
    int ps[] = {2, 4, 6, 8, 16};
    for (int t = 0; t < 5; t++) {
        int P = ps[t];
        pthread_t th[16];
        struct timespec t0, t1;
        pthread_barrier_init(&bar, NULL, P);
        clock_gettime(CLOCK_MONOTONIC, &t0);
        for (int i = 0; i < P; i++) pthread_create(&th[i], NULL, worker, NULL);
        for (int i = 0; i < P; i++) pthread_join(th[i], NULL);
        clock_gettime(CLOCK_MONOTONIC, &t1);
        pthread_barrier_destroy(&bar);
        double s = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
        printf("P=%2d  %6.1f us per barrier\n", P, 1e6 * s / ITERS);
    }
    return 0;
}
