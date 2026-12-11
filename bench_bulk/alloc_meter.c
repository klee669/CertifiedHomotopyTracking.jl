#define _GNU_SOURCE
#include <stdint.h>
#include <stdatomic.h>
#include <stddef.h>
#include <unistd.h>
#include <stdio.h>
#include <errno.h>
#include <malloc.h>
extern void *__libc_malloc(size_t), *__libc_calloc(size_t,size_t), *__libc_realloc(void*,size_t), *__libc_memalign(size_t,size_t);
static _Atomic uint64_t b,n;
static inline void count(void *p,size_t k){if(p){atomic_fetch_add_explicit(&b,k,memory_order_relaxed);atomic_fetch_add_explicit(&n,1,memory_order_relaxed);}}
void *malloc(size_t k){void*p=__libc_malloc(k);count(p,k);return p;}
void *calloc(size_t a,size_t k){void*p=__libc_calloc(a,k);count(p,a*k);return p;}
void *realloc(void*q,size_t k){void*p=__libc_realloc(q,k);count(p,k);return p;}
void *memalign(size_t a,size_t k){void*p=__libc_memalign(a,k);count(p,k);return p;}
void *aligned_alloc(size_t a,size_t k){return memalign(a,k);}
int posix_memalign(void **q,size_t a,size_t k){if(a<sizeof(void*)||(a&(a-1)))return EINVAL;void*p=memalign(a,k);if(!p)return ENOMEM;*q=p;return 0;}
uint64_t meter_b(void){return atomic_load(&b);}
uint64_t meter_n(void){return atomic_load(&n);}
__attribute__((destructor)) static void finish(void){char s[128];int k=snprintf(s,sizeof(s),"METER bytes=%llu calls=%llu\n",(unsigned long long)meter_b(),(unsigned long long)meter_n());write(2,s,k);}
