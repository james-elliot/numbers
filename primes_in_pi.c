#include <stdio.h>
#include <stdlib.h>
#include <gmp.h>
#include <string.h>
#include "pi.h"

#define NB_DIGITS 1000
void find_primes_in_pi()
{
  char *s=pi_chudnovski(NB_DIGITS*10);
  char *start=s+1;
  mpz_t nb;
  int top=0,itop;
  mpz_init(nb);

  for (int i=2;i<=NB_DIGITS;i++) {
    char *curr=start;
    int done=0;
    while ((curr+i-start)<=strlen(start)) {
      if (curr[0]!=0)
	{
	  //	  memcpy(str,curr,i);
	  //	  str[i]=0;
	  char c = curr[i];
	  curr[i]=0;
	  mpz_set_str(nb,curr,10);
	  //	  printf("curr=%s\n",curr);
	  int ret=mpz_probab_prime_p(nb,50);
	  if (ret>=1) {
	    printf("%s %d %ld\n",curr,i,curr-start);
	    if (curr-start>top) {
	      top=curr-start;
	      itop=i;
	    }
	    done=1;
	    curr[i]=c;
	    break;
	  }
	  curr[i]=c;
	}
      curr++;
    }
    if (done==0) printf("Failed for %d\n",i);
  }
  printf("%d %d\n",top,itop);
  mpz_clear(nb);
  free(s);
}

#define MAX_DIGITS 100000
void find_primes_starting_pi()
{
  char *s=pi_chudnovski(MAX_DIGITS);
  char *start=s+1;
  mpz_t nb;

  mpz_init(nb);
  for (int i=2;i<=MAX_DIGITS;i++) {
    if (i%100==0) {
      printf("%d ",i);
      fflush(stdout);
    }
    char c = start[i];
    start[i]=0;
    mpz_set_str(nb,start,10);
    int ret=mpz_probab_prime_p(nb,20);
    if (ret>=1) {
      printf("\n%s %d\n",start,i);
      fflush(stdout);
    }
    start[i]=c;
  }
  mpz_clear(nb);
  free(s);
}

typedef struct _Params {
  int64_t start;
  int64_t step;
} Params;

#include <pthread.h>
#include <semaphore.h>
sem_t sem_stdout;
static void *do_search(void *arg)
{
  Params *pr=arg;
  char *s=pi_gauss(MAX_DIGITS);
  char *start=s+1;
  mpz_t nb;

  mpz_init(nb);
  for (int i=pr->start;i<=MAX_DIGITS;i+=pr->step) {
    if (((i-pr->start)/pr->step)%100==0) {
      sem_wait(&sem_stdout);
      printf("%d ",i);
      fflush(stdout);
      sem_post(&sem_stdout);
    }
    char c = start[i];
    start[i]=0;
    mpz_set_str(nb,start,10);
    int ret=mpz_probab_prime_p(nb,20);
    if (ret>=1) {
      sem_wait(&sem_stdout);
      printf("\n%s %d\n",start,i);
      fflush(stdout);
      sem_post(&sem_stdout);
    }
    start[i]=c;
  }
  mpz_clear(nb);
  free(s);
  return NULL;
}

#define NB_PROCESS 8
void find_primes_starting_pi_par(unsigned long int start) {
  Params pr[NB_PROCESS];
  pthread_t pids[NB_PROCESS];
  if (sem_init(&sem_stdout, 0, 1) != 0) {
    perror("Erreur lors de l'initialisation du sémaphore");
    exit(0);
  }
  for (int num=0;num<NB_PROCESS;num++) {
    pr[num].start =num+start ;
    pr[num].step = NB_PROCESS;
    int res = pthread_create(&pids[num], NULL, &do_search, &pr[num]);
    if (res != 0) {
      printf("Error in pthread_create\n");
      exit(-1);
    }
  }
  for (int num = 0; num < NB_PROCESS; num++) {
    int res = pthread_join(pids[num], NULL);
    if (res != 0) {
      printf("Error in pthread_join\n");
      exit(-1);
    }
  }
  sem_destroy(&sem_stdout);
}

int main() {
  find_primes_starting_pi_par(60000);
  //find_primes_in_pi();
}
