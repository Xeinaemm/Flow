#include <camb/camb_lensing.h>
#include <equations.h>
#include <flow_real_io.h>
#include <stdlib.h>
#include <stdio.h>
int main(int argc, char **argv){
 if(argc<3)return 1;
 int last=atoi(argv[2]), out=argc>4?atoi(argv[4]):150;
 if(last<=out)return 1;
 FILE *f=fopen(argv[1],"r");if(!f)return 1;
 real_t v[12], *phi=calloc(last+1,sizeof*phi);
 angular_power_t *cl=calloc(last+1,sizeof*cl),*lens=calloc(out+1,sizeof*lens),*target=calloc(out+1,sizeof*target);
 for(int i=2;i<=last;i++){
   for(int j=0;j<(i<=out?12:8);j++)if(real_read(f,&v[j]))return 2;
   if(v[0]!=i)return 3;
   real_t w=equation_cl_to_dl(i);
   cl[i]=(angular_power_t){.tt=v[1]/w,.ee=v[2]/w,.te=v[4]/w};
   phi[i]=v[5]/w/(i*(i+1));
   if(i<=out)target[i]=(angular_power_t){.tt=v[8],.ee=v[9],.bb=v[10],.te=v[11]};
 }
 fclose(f);
 camb_lensing_options_t op={.accuracy=argc>3?real_parse(argv[3],NULL):1.,.workers=1};
 if(camb_lens_scalar_parallel(cl,phi,last,out,op,lens))return 4;
 real_t high=0.,max[4]={0};int worst=0,at[4]={0};
 for(int i=2;i<=out;i++){
   real_t w=equation_cl_to_dl(i);
   real_t e=real_fabs(lens[i].bb*w/target[i].bb-1.);
   real_t errors[4]={real_fabs(lens[i].tt*w/target[i].tt-1.),real_fabs(lens[i].ee*w/target[i].ee-1.),e,real_fabs(lens[i].te*w-target[i].te)/real_sqrt(target[i].tt*target[i].ee)};
   for(int a=0;a<4;a++)if(errors[a]>max[a])max[a]=errors[a],at[a]=i;
   if(e>high)high=e,worst=i;
   if(i==2||i==30||i==150||i==out||i==5000)
     printf("%d BB=%s ref=%s frac=%s TTdiff=%s\n",i,REAL_TEXT(lens[i].bb*w),REAL_TEXT(target[i].bb),REAL_TEXT(e),REAL_TEXT(lens[i].tt*w/target[i].tt-1.));
 }
 printf("Worst BB at %d frac=%s\n",worst,REAL_TEXT(high));
 for(int a=0;a<4;a++)printf("%d %s at %d\n",a,REAL_TEXT(max[a]*100.),at[a]);
 return 0;
}
