#include "pi.h"
#include <stdio.h>
#include <string.h>
#include <time.h>

int main() {
  int nb =1000000;
  time_t start=clock();
  char *s1=pi_gauss(nb);
  printf("Gauss in %f seconds\n",((double)(clock()-start))/CLOCKS_PER_SEC);
  start=clock();
  char *s2=pi_machin(nb);
  printf("Machin in %f seconds\n",((double)(clock()-start))/CLOCKS_PER_SEC);
  start=clock();
  char *s3=pi_chudnovski(nb);
  printf("Chudnovski in %f seconds\n",((double)(clock()-start))/CLOCKS_PER_SEC);
  if (strcmp(s1,s2)!=0) printf("s1<>s2\n");
  if (strcmp(s1,s3)!=0) printf("s1<>s3\n");
  if (strcmp(s2,s3)!=0) printf("s2<>s3\n");
  //  printf("%s\n%s\n%s\n",s1,s2,s3);
}
