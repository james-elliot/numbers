#include <stdio.h>
#include <stdlib.h>
#include <gmp.h>
#include <string.h>
#include <pi-machin.h>

#define NB_DIGITS 1000
void find_primes_in_pi()
{
  char *s=compute_pi(NB_DIGITS*10);
  char *start=s+1;
  mpz_t nb;
  char str[NB_DIGITS+1];
  int top=0,itop;
  mpz_init(nb);

  printf("%ld %s\n",strlen(start),start);

  for (int i=2;i<=NB_DIGITS;i++) {
    char *curr=start;
    int done=0;
    while ((curr+i-start)<=strlen(start)) {
      if (curr[0]!=0)
	{
	  memcpy(str,curr,i);
	  str[i]=0;
	  mpz_set_str(nb,str,10);
	  int ret=mpz_probab_prime_p(nb,50);
	  if (ret>=1) {
	    printf("%s %d %ld\n",str,i,curr-start);
	    if (curr-start>top) {
	      top=curr-start;
	      itop=i;
	    }
	    done=1;
	    break;
	  }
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
  char *s=compute_pi(MAX_DIGITS);
  char *start=s+1;
  mpz_t nb;
  char str[MAX_DIGITS+1];

  mpz_init(nb);
  for (int i=2;i<=MAX_DIGITS;i++) {
    if (i%100==0) {
      printf("%d ",i);
      fflush(stdout);
    }
    memcpy(str,start,i);
    str[i]=0;
    mpz_set_str(nb,str,10);
    int ret=mpz_probab_prime_p(nb,20);
    if (ret>=1) {
      printf("\n%s %d\n",str,i);
      fflush(stdout);
    }
  }
  mpz_clear(nb);
  free(s);
}


int main() {
  find_primes_starting_pi()
}
