/* Validation only. Run at 384-bit precision and repeat at 512 bits. */
#include <stdio.h>
#include <stdlib.h>
#include <mpfr.h>
int main(int argc, char **argv){
  mpfr_t x,h,y,l,r,s;
  int p = argc == 2 ? atoi(argv[1]) : 384;
  mpfr_inits2(p,x,h,y,l,r,s,(mpfr_ptr)0);
  mpfr_set_ui_2exp(h,1,-p/4,MPFR_RNDN);
  for(int i=-16;i<=16;i+=2){
    mpfr_set_si(x,i,MPFR_RNDN);
    mpfr_ai(y,x,MPFR_RNDN);
    mpfr_sub(l,x,h,MPFR_RNDN);
    mpfr_add(r,x,h,MPFR_RNDN);
    mpfr_ai(l,l,MPFR_RNDN);
    mpfr_ai(r,r,MPFR_RNDN);
    mpfr_sub(s,r,l,MPFR_RNDN);
    mpfr_div_2ui(s,s,1,MPFR_RNDN);
    mpfr_div(s,s,h,MPFR_RNDN);
    mpfr_printf("%d %.42Re %.42Re\n",i,y,s);
  }
  const char *tests[]={"-1000","-87.5","-17.00001","-17","-16.99999","-11.375","-4.0879","-2.3381","-1","-.125","0.005","1","3.75","5.5","10.25","15","16.99999","17","17.00001","25","100"};
  for(size_t i=0;i<sizeof tests/sizeof *tests;++i){
    mpfr_set_str(x,tests[i],10,MPFR_RNDN);
    mpfr_ai(y,x,MPFR_RNDN);
    mpfr_printf("%s %.42Re\n",tests[i],y);
  }
  mpfr_clears(x,h,y,l,r,s,(mpfr_ptr)0);
  return 0;
}
