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


int main() {
  //  find_primes_starting_pi();
  find_primes_in_pi();
}
