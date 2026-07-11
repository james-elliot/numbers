#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define  UNKWOWN (-1)
#define  NOT_SOLVED (-2)

#define SIZE 400
#define MAX 30000000000LL
#define MAX_NB 11

uint add(int8_t *src,int8_t *dest,int nb,bool *fini) {
  *fini = true;
  int8_t carry = 0;
  for (int i=0;i<nb;i++) {
    if (src[i]!=src[nb-i-1]) *fini=false;
    int8_t res = src[i]+src[nb-i-1]+carry;
    if ((res-10) >= 0) {
      dest[i] = res-10;
      carry = 1;
    }
    else {
      dest[i] = res;
      carry = 0;
    }
  }
  if (carry) dest[nb++]=1;
  return nb;
}

typedef struct _Liste {
  int16_t nb_loops;
  uint64_t result;
} Liste;
Liste *liste;
int16_t *results;

uint add_and_store(int8_t *src,int8_t *dest,int nb,bool *fini,int nb_loops,int *nb_stored,int *to_add) {
  *fini = true;
  uint64_t res1=0,res2=0,m=1;
  int8_t carry = 0;
  for (int i=0;i<nb;i++) {
    if (src[i]!=src[nb-i-1]) *fini=false;
    res1+=m*src[i];
    res2+=m*src[nb-i-1];
    int8_t res = src[i]+src[nb-i-1]+carry;
    if ((res-10) >= 0) {
      dest[i] = res-10;
      carry = 1;
    }
    else {
      dest[i] = res;
      carry = 0;
    }
    m*=10;
  }
  if (carry)  dest[nb++]=1;

  if (res1<MAX) {
    if (results[res1]!=UNKWOWN) {
      *to_add=results[res1];
      *fini=true;
    }
    liste[*nb_stored].result=res1;
    liste[*nb_stored].nb_loops=nb_loops;
    (*nb_stored)++;
  }
  // Le palindrome n'est pas réversible avec un 0 comme premier chiffre (le palindrome de 10 est 01 pas 1)
  // Donc on ne peut pas le stocker en considérant qu'il faudra le même nombre d'étapes
  if  ((res2<MAX)&&(src[0]!=0)) {
    liste[*nb_stored].result=res2;
    liste[*nb_stored].nb_loops=nb_loops;
    (*nb_stored)++;
  }
  return nb;
}

void print_nb(int8_t *a,int nb) {
    for (int i = nb-1;i>=0;i--) printf("%c",a[i]+'0');
}

void string_to_nb(char *s,int8_t *a,int *nb) {
  *nb = strlen(s);
  for (int i=0;i < *nb;i++) a[i]=s[*nb-i-1]-'0';
}

void int_to_nb(uint64_t n,int8_t *a,int *nb) {
  int i=0;
  while (n!=0) {
  a[i++]=n%10;
  n=n/10;
  }
  *nb=i;
}

uint64_t nb_to_int(int8_t *a,int nb) {
  uint64_t m=1,res=0;
  for (int i=0;i< nb;i++) {
    res+=a[i]*m;
    m*=10;
  }
  return res;
}

int main() {
  int nb;
  int8_t *a,*b,*tmp;
  a=(int8_t *)malloc(SIZE*sizeof(int8_t));
  b=(int8_t *)malloc(SIZE*sizeof(int8_t));
  liste=(Liste *)malloc(8*MAX_NB*sizeof(Liste));
  results=(int16_t *)malloc(MAX*sizeof(int16_t));
  memset(results,0xFF,MAX*sizeof(int16_t));
//  char *s="73";
//  string_to_nb(s,a,&nb);
//  print_nb(a,nb);
  int max_loops=-1;
  clock_t start, end;
  double cpu_time_used;
  start = clock();
  for (uint64_t n=1;n<MAX;n++) {
    if ((n&((1<<30)-1))==0) {
      end = clock();
      cpu_time_used = ((double) (end - start)) / CLOCKS_PER_SEC;
      printf("check:%ld in %f seconds\n",n,cpu_time_used);
    }
    if (results[n]==UNKWOWN) {
      int_to_nb(n,a,&nb);
      bool fini;
      int nb_loops=0;
      int nb_stored=0;
      while (true) {
	int new_nb;
	int to_add=0;
	if (nb<=MAX_NB) 	new_nb = add_and_store(a,b,nb,&fini,nb_loops,&nb_stored,&to_add);
	else new_nb = add(a,b,nb,&fini);
	
	if ((fini)&&(to_add!=NOT_SOLVED)) {
	  for (int i=0;i<nb_stored;i++)  results[liste[i].result]=nb_loops-liste[i].nb_loops+to_add;
	  if  (nb_loops>max_loops) {
	    end = clock();
	    cpu_time_used = ((double) (end - start)) / CLOCKS_PER_SEC;
	    printf("%ld:",n);
	    print_nb(a,nb);
	    printf(" solved in %d loops with %d digits after %f seconds\n",nb_loops,nb,cpu_time_used);
	    max_loops=nb_loops;
	  }
	  break;
	}
	nb=new_nb;
	if ((nb==SIZE-1) || ((fini)&&(to_add==NOT_SOLVED))) {
	  //	  printf("%d:",n);
	  //	  printf("not solved in %d iterations\n",nb_loops);
	  // max_ind parce que pas de solution
	  results[n]=NOT_SOLVED;
	  for (int i=0;i<nb_stored;i++) results[liste[i].result]=NOT_SOLVED;
	  break;
	}
	nb_loops++;
	tmp=a;
	a=b;
	b=tmp;
      }
    }
  }
}
