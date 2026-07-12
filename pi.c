// Three different algorithms for computing pi
// Machin is the classical formula: 16*Arctan(1/5)-4*Arctan(1/239)

// Gauss-Legendre requires the minimal number of iterations
// but computations are in multiprecision floats and are slower than Chudnovski

// Chudnovski is the fastest, based on a Formula by Ramanujan

// Timings for 1,000,000 digits
// Gauss: 1.2s, Machin: 149.7, Chudnovski: 0.4s

// Compile with -lgmp -lm
#include <stdio.h>
#include <stdlib.h>
#include <gmp.h>
#include <string.h>
#include <math.h>
#include "pi.h"

#define INV_LOG2 3.321928094887362
char *pi_gauss(unsigned long digits) {
  mpf_t a,b,t,precision,d;
  mp_bitcnt_t bp= (mp_bitcnt_t)(((double)digits)*INV_LOG2+64);

  mpf_init2(a,bp);
  mpf_init2(b,bp);
  mpf_init2(t,bp);
  mpf_init2(d,bp);
  mpf_init2(precision,bp);

  mpf_set_ui(precision,1);
  mpf_div_2exp(precision,precision,bp);
  // a=1
  mpf_set_ui(a,1);
  // t=1/4
  mpf_set_ui(t,1);
  mpf_div_ui(t,t,4);
  // b=Sqrt[2]/2
  mpf_set_ui(b,2);
  mpf_sqrt(b,b);
  mpf_div_ui(b,b,2);

  int i;
  for (i=0;;i++) {
    // a is always > b
    mpf_sub(d,a,b);
    if (mpf_cmp(d,precision)<0) break;
    //newt
    mpf_div_ui(d,d,2);
    mpf_mul(d,d,d);
    mpf_mul_2exp(d,d,i);
    mpf_sub(t,t,d);
    // newb=sqrt(a*b)
    // newa = (a+b)/2
    mpf_mul(d,a,b);
    mpf_add(a,a,b);
    mpf_div_ui(a,a,2);
    mpf_sqrt(b,d);
  } ;

  mpf_add(d,a,b);
  mpf_mul(d,d,d);
  mpf_div(d,d,t);
  mpf_div_ui(d,d,4);
  mp_exp_t expptr;
  // On veut les décimales sans arrondi, donc en récupère une de plus
  char *s=mpf_get_str(NULL,&expptr,10,digits+2,d);
  // Puis on la supprime
  s[digits+1]=0;
  //Cleanup
  mpf_clear(a);
  mpf_clear(b);
  mpf_clear(t);
  mpf_clear(d);
  mpf_clear(precision);

  return s;
}

// Fonction pour calculer : scale * arctan(1/x)
static void arctan_integer(mpz_t res, unsigned long x, mpz_t scale) {
    mpz_t term, step, x2;
    mpz_init(term);
    mpz_init(step);
    mpz_init(x2);
    // x2 = x^2
    mpz_set_ui(x2, x);
    mpz_mul_ui(x2, x2, x);
    // term = scale / x
    mpz_tdiv_q_ui(term, scale, x);
    mpz_set(res, term);
    unsigned long divisor = 3;
    int sign = -1;
    // Boucle de la série de Taylor
    while (mpz_cmp_ui(term, 0) > 0) {
        // term = term / x^2
        mpz_tdiv_q(term, term, x2); 
        if (mpz_cmp_ui(term, 0) == 0) break;
        // step = term / divisor
        mpz_tdiv_q_ui(step, term, divisor);
        // Alternance des signes (+ et -)
        if (sign == -1) {
            mpz_sub(res, res, step);
        } else {
            mpz_add(res, res, step);
        }
        divisor += 2;
        sign = -sign;
    }
    mpz_clear(term);
    mpz_clear(step);
    mpz_clear(x2);
}

char *pi_machin(unsigned long digits) {
    // Ajout d'une marge de précision (garde) de 5 chiffres 
    // pour éviter les erreurs d'arrondi sur les derniers chiffres
    unsigned long guard_digits = 5; 
    mpz_t scale, pi, arc5, arc239, margin;

    mpz_init(scale);
    mpz_init(pi);
    mpz_init(arc5);
    mpz_init(arc239);
    mpz_init(margin);
    // Initialisation de l'échelle : scale = 10^(digits + guard_digits)
    mpz_ui_pow_ui(scale, 10, digits + guard_digits);
    // 1. Calcul de arctan(1/5)
    arctan_integer(arc5, 5, scale);
    // 2. Calcul de arctan(1/239)
    arctan_integer(arc239, 239, scale);
    // 3. Application de la formule : pi/4 = 4 * arc5 - arc239
    mpz_mul_ui(pi, arc5, 4);
    mpz_sub(pi, pi, arc239);
    // 4. pi = 4 * (pi/4)
    mpz_mul_ui(pi, pi, 4);
    // 5. Suppression des chiffres de garde (division par 10^5)
    mpz_ui_pow_ui(margin, 10, guard_digits);
    mpz_tdiv_q(pi, pi, margin);
    //    gmp_printf("Pi = %Zd\n", pi);
    char *s=mpz_get_str(NULL,10,pi);

    mpz_clear(scale);
    mpz_clear(pi);
    mpz_clear(arc5);
    mpz_clear(arc239);
    mpz_clear(margin);
    return s;
}



/* Pi computation using Chudnovsky's algortithm.

 * Copyright 2002, 2005 Hanhong Xue (macroxue at yahoo dot com)

 * Slightly modified 2005 by Torbjorn Granlund to allow more than 2G
   digits to be computed.

  * Turned into a function and simplified by JM Alliot 2026
  
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 * 1. Redistributions of source code must retain the above copyright notice,
 * this list of conditions and the following disclaimer.
 * 2. Redistributions in binary form must reproduce the above copyright notice,
 * this list of conditions and the following disclaimer in the documentation
 * and/or other materials provided with the distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE AUTHORS ``AS IS'' AND ANY EXPRESS OR
 * IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF
 * MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED.  IN NO
 * EVENT SHALL THE AUTHORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
 * SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
 * PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS;
 * OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY,
 * WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR
 * OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF
 * ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */


#define A   13591409
#define B   545140134
#define C   640320
#define D   12

#define BITS_PER_DIGIT   3.32192809488736234787
#define DIGITS_PER_ITER  14.1816474627254776555
#define DOUBLE_PREC      53

#define min(x,y) ((x)<(y)?(x):(y))
#define max(x,y) ((x)>(y)?(x):(y))

typedef struct {
  unsigned long max_facs;
  unsigned long num_facs;
  unsigned long *fac;
  unsigned long *pow;
} fac_t[1];

typedef struct {
  long int fac;
  long int pow;
  long int nxt;
} sieve_t;

static sieve_t *sieve;
static long int sieve_size;
static fac_t   ftmp, my_fmul;

#define INIT_FACS 32


static void fac_reset(fac_t f)
{
  f[0].num_facs = 0;
}

static void fac_init_size(fac_t f, long int s)
{
  if (s<INIT_FACS)
    s=INIT_FACS;

  f[0].fac  = malloc(s*sizeof(unsigned long)*2);
  f[0].pow  = f[0].fac + s;
  f[0].max_facs = s;

  fac_reset(f);
}

static void fac_init(fac_t f)
{
  fac_init_size(f, INIT_FACS);
}

static void fac_clear(fac_t f)
{
  free(f[0].fac);
}

static void fac_resize(fac_t f, long int s)
{
  if (f[0].max_facs < s) {
    fac_clear(f);
    fac_init_size(f, s);
  }
}

/* f = base^pow */
static void fac_set_bp(fac_t f, unsigned long base, long int pow)
{
  long int i;
  for (i=0, base/=2; base>0; i++, base = sieve[base].nxt) {
    f[0].fac[i] = sieve[base].fac;
    f[0].pow[i] = sieve[base].pow*pow;
  }
  f[0].num_facs = i;
}

/* r = f*g */
static void fac_mul2(fac_t r, fac_t f, fac_t g)
{
  unsigned long int i, j, k;

  for (i=j=k=0; i<f[0].num_facs && j<g[0].num_facs; k++) {
    if (f[0].fac[i] == g[0].fac[j]) {
      r[0].fac[k] = f[0].fac[i];
      r[0].pow[k] = f[0].pow[i] + g[0].pow[j];
      i++; j++;
    } else if (f[0].fac[i] < g[0].fac[j]) {
      r[0].fac[k] = f[0].fac[i];
      r[0].pow[k] = f[0].pow[i];
      i++;
    } else {
      r[0].fac[k] = g[0].fac[j];
      r[0].pow[k] = g[0].pow[j];
      j++;
    }
  }
  for (; i<f[0].num_facs; i++, k++) {
    r[0].fac[k] = f[0].fac[i];
    r[0].pow[k] = f[0].pow[i];
  }
  for (; j<g[0].num_facs; j++, k++) {
    r[0].fac[k] = g[0].fac[j];
    r[0].pow[k] = g[0].pow[j];
  }
  r[0].num_facs = k;
}

/* f *= g */
static void fac_mul(fac_t f, fac_t g)
{
  fac_t tmp;
  fac_resize(my_fmul, f[0].num_facs + g[0].num_facs);
  fac_mul2(my_fmul, f, g);
  tmp[0]  = f[0];
  f[0]    = my_fmul[0];
  my_fmul[0] = tmp[0];
}

/* f *= base^pow */
static void fac_mul_bp(fac_t f, unsigned long base, unsigned long pow)
{
  fac_set_bp(ftmp, base, pow);
  fac_mul(f, ftmp);
}

/* remove factors of power 0 */
static void fac_compact(fac_t f)
{
  unsigned long int i, j;
  for (i=0, j=0; i<f[0].num_facs; i++) {
    if (f[0].pow[i]>0) {
      if (j<i) {
	      f[0].fac[j] = f[0].fac[i];
	f[0].pow[j] = f[0].pow[i];
      }
      j++;
    }
  }
  f[0].num_facs = j;
}

/* convert factorized form to number */
static void bs_mul(mpz_t r, long int a, long int b)
{
  long int i;
  unsigned long int j;
  if (b-a<=32) {
    mpz_set_ui(r, 1);
    for (i=a; i<b; i++)
      for (j=0; j<my_fmul[0].pow[i]; j++)
	mpz_mul_ui(r, r, my_fmul[0].fac[i]);
  } else {
    mpz_t r2;
    mpz_init(r2);
    bs_mul(r2, a, (a+b)/2);
    bs_mul(r, (a+b)/2, b);
    mpz_mul(r, r, r2);
    mpz_clear(r2);
  }
}

static mpz_t    gcd;
#if HAVE_DIVEXACT_PREINV
static mpz_t    mgcd;
void mpz_invert_mod_2exp (mpz_ptr, mpz_srcptr);
void mpz_divexact_pre (mpz_ptr, mpz_srcptr, mpz_srcptr, mpz_srcptr);
#endif

/* f /= gcd(f,g), g /= gcd(f,g) */
static void fac_remove_gcd(mpz_t p, fac_t fp, mpz_t g, fac_t fg)
{
  unsigned long int i, j;
  long int k, c;
  fac_resize(my_fmul, min(fp->num_facs, fg->num_facs));
  for (i=j=k=0; i<fp->num_facs && j<fg->num_facs; ) {
    if (fp->fac[i] == fg->fac[j]) {
      c = min(fp->pow[i], fg->pow[j]);
      fp->pow[i] -= c;
      fg->pow[j] -= c;
      my_fmul->fac[k] = fp->fac[i];
      my_fmul->pow[k] = c;
      i++; j++; k++;
    } else if (fp->fac[i] < fg->fac[j]) {
      i++;
    } else {
      j++;
    }
  }
  my_fmul->num_facs = k;

  if (my_fmul->num_facs) {
    bs_mul(gcd, 0, my_fmul->num_facs);
#if HAVE_DIVEXACT_PREINV
    mpz_invert_mod_2exp (mgcd, gcd);
    mpz_divexact_pre (p, p, gcd, mgcd);
    mpz_divexact_pre (g, g, gcd, mgcd);
#else
#define SIZ(x) x->_mp_size
    mpz_divexact(p, p, gcd);
    mpz_divexact(g, g, gcd);
#endif
    fac_compact(fp);
    fac_compact(fg);
  }
}

/*///////////////////////////////////////////////////////////////////////////*/


static mpz_t   *pstack, *qstack, *gstack;
static fac_t  *fpstack, *fgstack;
static long int      top = 0;
static double   progress=0, percent;

#define p1 (pstack[top])
#define q1 (qstack[top])
#define g1 (gstack[top])
#define fp1 (fpstack[top])
#define fg1 (fgstack[top])

#define p2 (pstack[top+1])
#define q2 (qstack[top+1])
#define g2 (gstack[top+1])
#define fp2 (fpstack[top+1])
#define fg2 (fgstack[top+1])

/* binary splitting */
static void bs(unsigned long a, unsigned long b, unsigned gflag, long int level)
{
  unsigned long i, mid;

  if (b-a==1) {
    /*
      g(b-1,b) = (6b-5)(2b-1)(6b-1)
      p(b-1,b) = b^3 * C^3 / 24
      q(b-1,b) = (-1)^b*g(b-1,b)*(A+Bb).
    */
    mpz_set_ui(p1, b);
    mpz_mul_ui(p1, p1, b);
    mpz_mul_ui(p1, p1, b);
    mpz_mul_ui(p1, p1, (C/24)*(C/24));
    mpz_mul_ui(p1, p1, C*24);

    mpz_set_ui(g1, 2*b-1);
    mpz_mul_ui(g1, g1, 6*b-1);
    mpz_mul_ui(g1, g1, 6*b-5);

    mpz_set_ui(q1, b);
    mpz_mul_ui(q1, q1, B);
    mpz_add_ui(q1, q1, A);
    mpz_mul   (q1, q1, g1);
    if (b%2)
      mpz_neg(q1, q1);

    i=b;
    while ((i&1)==0) i>>=1;
    fac_set_bp(fp1, i, 3);	/*  b^3 */
    fac_mul_bp(fp1, 3*5*23*29, 3);
    fp1[0].pow[0]--;

    fac_set_bp(fg1, 2*b-1, 1);	/* 2b-1 */
    fac_mul_bp(fg1, 6*b-1, 1);	/* 6b-1 */
    fac_mul_bp(fg1, 6*b-5, 1);	/* 6b-5 */

    if (b>(long unsigned int)(progress)) {
      progress += percent*2;
    }

  } else {
    /*
      p(a,b) = p(a,m) * p(m,b)
      g(a,b) = g(a,m) * g(m,b)
      q(a,b) = q(a,m) * p(m,b) + q(m,b) * g(a,m)
    */
    mid = a+(b-a)*0.5224;     /* tuning parameter */
    bs(a, mid, 1, level+1);

    top++;
    bs(mid, b, gflag, level+1);
    top--;

    if (level>=4) {           /* tuning parameter */
      fac_remove_gcd(p2, fp2, g1, fg1);
    }

    mpz_mul(p1, p1, p2);
    mpz_mul(q1, q1, p2);
    mpz_mul(q2, q2, g1);
    mpz_add(q1, q1, q2);
    fac_mul(fp1, fp2);

    if (gflag) {
      mpz_mul(g1, g1, g2);
      fac_mul(fg1, fg2);
    }
  }
}

static void build_sieve(long int n, sieve_t *s)
{
  long int m, i, j, k;

  sieve_size = n;
  m = (long int)sqrt(n);
  memset(s, 0, sizeof(sieve_t)*n/2);

  s[1/2].fac = 1;
  s[1/2].pow = 1;

  for (i=3; i<=n; i+=2) {
    if (s[i/2].fac == 0) {
      s[i/2].fac = i;
      s[i/2].pow = 1;
      if (i<=m) {
	for (j=i*i, k=i/2; j<=n; j+=i+i, k++) {
	  if (s[j/2].fac==0) {
	    s[j/2].fac = i;
	    if (s[k].fac == i) {
	      s[j/2].pow = s[k].pow + 1;
	      s[j/2].nxt = s[k].nxt;
	    } else {
	      s[j/2].pow = 1;
	      s[j/2].nxt = k;
	    }
	  }
	}
      }
    }
  }
}



char *pi_chudnovski(unsigned long int d)
{
  mpf_t  pi, qi;
  long int i, depth=1, terms;

  terms = d/DIGITS_PER_ITER;
  while ((1L<<depth)<terms)
    depth++;
  depth++;
  percent = terms/100.0;


  sieve_size = max(3*5*23*29+1, terms*6);
  sieve = (sieve_t *)malloc(sizeof(sieve_t)*sieve_size/2);
  build_sieve(sieve_size, sieve);


  /* allocate stacks */
  pstack = malloc(sizeof(mpz_t)*depth);
  qstack = malloc(sizeof(mpz_t)*depth);
  gstack = malloc(sizeof(mpz_t)*depth);
  fpstack = malloc(sizeof(fac_t)*depth);
  fgstack = malloc(sizeof(fac_t)*depth);
  for (i=0; i<depth; i++) {
    mpz_init(pstack[i]);
    mpz_init(qstack[i]);
    mpz_init(gstack[i]);
    fac_init(fpstack[i]);
    fac_init(fgstack[i]);
  }
  mpz_init(gcd);
#if HAVE_DIVEXACT_PREINV
  mpz_init(mgcd);
#endif
  fac_init(ftmp);
  fac_init(my_fmul);

  /* begin binary splitting process */
  if (terms<=0) {
    mpz_set_ui(p2,1);
    mpz_set_ui(q2,0);
    mpz_set_ui(g2,1);
  } else {
    bs(0,terms,0,0);
  }

  free(sieve);

#if HAVE_DIVEXACT_PREINV
  mpz_clear(mgcd);
#endif
  mpz_clear(gcd);
  fac_clear(ftmp);
  fac_clear(my_fmul);

  for (i=1; i<depth; i++) {
    mpz_clear(pstack[i]);
    mpz_clear(qstack[i]);
    mpz_clear(gstack[i]);
    fac_clear(fpstack[i]);
    fac_clear(fgstack[i]);
  }

  mpz_clear(gstack[0]);
  fac_clear(fpstack[0]);
  fac_clear(fgstack[0]);

  free(gstack);
  free(fpstack);
  free(fgstack);

  /* prepare to convert integers to floats */
  mpf_set_default_prec((long int)(d*BITS_PER_DIGIT+16));

  /*
	  p*(C/D)*sqrt(C)
    pi = -----------------
	     (q+A*p)
  */


  mpz_addmul_ui(q1, p1, A);
  mpz_mul_ui(p1, p1, C/D);

  mpf_init(pi);
  mpf_set_z(pi, p1);
  mpz_clear(p1);

  mpf_init(qi);
  mpf_set_z(qi, q1);
  mpz_clear(q1);

  free(pstack);
  free(qstack);

  /* initialize temp float variables for sqrt & div */

  /* final step */
  mpf_div(qi, pi, qi);
  mpf_set_ui(pi,C);
  mpf_sqrt(pi,pi);
  mpf_mul(qi, qi, pi);

  mp_exp_t expptr;
  // On veut les décimales sans arrondi, donc en récupère une de plus
  char *s=mpf_get_str(NULL,&expptr,10,d+2,qi);
  // Puis on la supprime
  s[d+1]=0;

  /* free float resources */
  mpf_clear(pi);
  mpf_clear(qi);

  return s;
}

