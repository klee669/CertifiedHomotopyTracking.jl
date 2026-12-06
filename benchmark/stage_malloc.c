/* Linux/glibc profiling run only. Record requested bytes, not live memory. */
#include <stdint.h>
#include <stddef.h>
extern void *__libc_malloc(size_t);
extern void *__libc_calloc(size_t,size_t);
extern void *__libc_realloc(void*,size_t);
extern void *__libc_memalign(size_t,size_t);
static __thread uint64_t bytes, calls;
static void count(void *p,size_t n){if(p){bytes+=n; ++calls;}}
void *malloc(size_t n){void *p=__libc_malloc(n); count(p,n); return p;}
void *calloc(size_t n,size_t s){void *p=__libc_calloc(n,s); count(p,n*s); return p;}
void *realloc(void *old,size_t n){void *p=__libc_realloc(old,n); count(p,n); return p;}
void *aligned_alloc(size_t a,size_t n){void *p=__libc_memalign(a,n); count(p,n); return p;}
int posix_memalign(void **out,size_t a,size_t n){
    if(a<sizeof(void*) || (a&(a-1))) return 22;
    void *p=__libc_memalign(a,n); if(!p) return 12;
    *out=p; count(p,n); return 0;
}
void stage_counts(uint64_t *b,uint64_t *n){*b=bytes;*n=calls;}
