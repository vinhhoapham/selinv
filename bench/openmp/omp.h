/* Minimal omp.h: the parts of the OpenMP API mgcv/excursions use; LLVM libomp ABI. */
#ifndef MINI_OMP_H
#define MINI_OMP_H
#ifdef __cplusplus
extern "C" {
#endif
typedef struct omp_lock_t { void *_lk; } omp_lock_t;
int omp_get_num_procs(void); int omp_get_max_threads(void); int omp_get_num_threads(void);
int omp_get_thread_num(void); void omp_set_num_threads(int); int omp_in_parallel(void);
void omp_set_dynamic(int); int omp_get_dynamic(void); double omp_get_wtime(void);
void omp_init_lock(omp_lock_t *); void omp_set_lock(omp_lock_t *); void omp_unset_lock(omp_lock_t *);
void omp_destroy_lock(omp_lock_t *);
#ifdef __cplusplus
}
#endif
#endif
