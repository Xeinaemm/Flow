#include <camb/camb_time_evolution.h>
#include <late_model.h>
#include <camb/camb_quintessence.h>
#include <flow_real_io.h>
#include "camb_reference.h"
#include <time.h>
#include <stdlib.h>
#include <string.h>
int main(int argc,char **argv){
const char *models[]={"qfit","qfit2","q2","q3","q4","qhalf","qfit","qfit2"};
for(int pass=0; pass<3;++pass){int j=2;
real_t step=pass==0?.5:pass==1?.25:.125;
printf("pass %d step %.2f\n",pass,(double)step);
const char *name=models[j];if(argc>1&&j!=atoi(argv[1]))continue;
clock_t start=clock();
cmb_cosmology_t c=camb_reference_cosmology(REAL_C(.054),REAL_C(.06));c.accuracy=2.;
cmb_history_t h={0};
char file[256];snprintf(file,sizeof file,"reference/exports/q-%s-ref.dat",name);
FILE *input=fopen(file,"r");char header[256];fgets(header,sizeof header,input);
camb_dark_energy_options_t de={.kind=CAMB_DE_QUINTESSENCE,.quintessence=camb_quintessence_defaults};
camb_quintessence_options_t *q=&de.quintessence;
switch(j){
case 0:q->angle=REAL_C(2.8);q->f=REAL_C(0.13581401213272493);q->m=REAL_C(1.8761476078829195E-55);break;
case 1:q->f=REAL_C(0.054197363793147754);q->m=REAL_C(2.2552269868632864E-55);break;
case 2:q->n=2.;q->angle=REAL_C(2.6);q->f=REAL_C(.11);q->m=REAL_C(2.5e-54);break;
case 3:break;
case 4:q->n=4.;q->angle=REAL_C(2.8);q->f=REAL_C(.08);q->m=REAL_C(1.5e-54);break;
case 5:q->n=2.5;q->angle=REAL_C(2.8);q->f=REAL_C(.08);q->m=REAL_C(2.5e-54);break;
case 6:q->angle=REAL_C(2.8);q->redshift=3500.;q->fraction=REAL_C(.08);break;
case 7:q->redshift=3000.;q->fraction=REAL_C(.05);break;}
c.dark_energy=&de;real_t w=-1.,wa=0.;
printf("model %s %d\n",name,j);fflush(stdout);
if(camb_cmb_history_build_cpl(&c,w,wa,(pass==2?8001:4001),policy_constants.cmb_history.minimum_initial_a,(pass==2?2400:800),&h)){puts("history failed");return 1;}
h.radiation=CAMB_RADIATION_CMB;
if(cmb_history_set_mode_range(&h,REAL_C(3000.)/h.background[h.count-1].eta,c.accuracy))return 1;
enum {m=5, columns=11};
real_t max[columns]={0},rms[columns]={0},norm[columns]={0};
for(int mode=0;mode<3;++mode){
real_t k,t[m],exp[m][columns];camb_time_sample_t rows[m];
for(int i=0;i<m;++i){
if(real_read(input,&k)||real_read(input,&t[i]))return 1;
for(int p=0;p<columns;++p)if(real_read(input,&exp[i][p]))return 1;
}
if(camb_scalar_time_evolution_at(&c,&h,k,NULL,step,t,m,rows)){puts("time failed");return 1;}
for(int i=0;i<m;++i){
camb_time_sample_t r=rows[i];camb_matter_transfer_t a=r.transfer;
real_t actual[]={r.a,r.conformal_hubble,a.cdm,a.baryon,a.total,a.total_de,a.k2_weyl,r.growth,r.temperature_source,r.polarization_source,r.lensing_source};
for(int p=0;p<columns;++p){
real_t diff=actual[p]-exp[i][p];if(p==8) printf(" %.4g %.0f T %.6g rel %.6g  PP %.6g growth %.6g weyl %.6g a %.6g H %.6g\n",(double)k,(double)t[i],(double)actual[p],(double)(diff/exp[i][p]),(double)(actual[10]/exp[i][10]-1.),(double)(actual[7]/exp[i][7]-1.),(double)(actual[6]/exp[i][6]-1.),(double)(actual[0]/exp[i][0]-1.),(double)(actual[1]/exp[i][1]-1.));max[p]=real_fmax(max[p],real_fabs(diff/exp[i][p]));rms[p]+=diff*diff;norm[p]+=exp[i][p]*exp[i][p];}
}
}
printf("max");for(int p=0;p<columns;++p)printf(" %.4g",(double)max[p]);printf("\nrms");for(int p=0;p<columns;++p)printf(" %.4g",(double)real_sqrt(rms[p]/norm[p]));puts("");fflush(stdout);
cmb_history_release(&h);fclose(input);
}
}
