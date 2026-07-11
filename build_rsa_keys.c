#include <stdio.h>
#include <gmp.h>

int main(void) {
  mpz_t x, y, z1, z2, result;
  gmp_randstate_t state;
  mp_bitcnt_t b;

  b=200;
  gmp_randinit_default(state);
  //    mpz_init_set_str(x, "7612058254738945", 10);
  //    mpz_init_set_str(y, "9263591128439081", 10);
  mpz_init(x);
  mpz_init(y);
  mpz_urandomb(x,state,b);
  mpz_urandomb(y,state,b);
  gmp_printf("%Zd %Zd\n",x,y);
  
  mpz_init(z1);
  mpz_init(z2);
  mpz_init(result);
  
  int res = mpz_prevprime(z1,x);
  gmp_printf("%Zd %d\n",z1,res);
  res = mpz_prevprime(z2,y);
  gmp_printf("%Zd %d\n",z2,res);
  mpz_mul(result,z1,z2);
  gmp_printf("%Zd\n",result);
  
  mpz_clear(x);
  mpz_clear(y);
  mpz_clear(z1);
  mpz_clear(z2);
  mpz_clear(result);
  
  
  return 0;
}
