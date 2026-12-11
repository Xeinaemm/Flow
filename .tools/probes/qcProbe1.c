#include <late_model.h>
#include <camb/camb_quintessence.h>
#include <flow_real_io.h>
#include "camb_reference.h"
#include <time.h>
#include <stdlib.h>
#include <string.h>
int main(int argc,char **argv){
const char *models[]={"qfit","qfit2","q2","q3","q4","qhalf","qfit","qfit2"};
for(int j=0;j<8;++j){
const char *name=models[j];if(argc>1&&j!=atoi(argv[1]))continue;
clock_t start=clock();
cmb_cosmology_t c=camb_reference_cosmology(REAL_C(.054),REAL_C(.06));c.accuracy=2.;
late_cosmology_t late={c.hubble,c.omega_b,c.omega_c,c.temperature,c.neff,c.sum_mnu};
late_model_t model;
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
printf("%s %d",name,j);fflush(stdout);
if(late_model_init_neutrinos(&late,sizeof late,0.,-1.,0.,(camb_neutrino_settings_t){0},&de,&model)){puts(" Init failed");continue;}
camb_quintessence_summary_t s=model.dark_energy.peak;
printf(" zc %s fde %s log %zu linear %zu f %s m %s time %.1f\n",REAL_TEXT(s.redshift),REAL_TEXT(s.fraction),s.log_points,s.linear_points,REAL_TEXT(s.f),REAL_TEXT(s.m),(clock()-start)/(double)CLOCKS_PER_SEC);
fflush(stdout);
char file[256];snprintf(file,sizeof file,"reference/exports/q-%s-bg.dat",name);
FILE *input=fopen(file,"r");char line[512];if(!input)return 1;
real_t err[2]={},norm[2]={},max[2]={};
int count=0;
while(fgets(line,sizeof line,input)){
real_t row[4];if(real_read_row(line,row,4)<3)return 1;
camb_quintessence_sample_t c=camb_quintessence_at(model.dark_energy.field,row[0]);
real_t v[]={c.phi,c.phi_dot};
for(int k=0;k<2;k++){
real_t diff=v[k]-row[k+1];err[k]+=diff*diff;norm[k]+=row[k+1]*row[k+1];max[k]=real_fmax(max[k],real_fabs(diff));}
++count;}
printf("  rows %d",count);for(int k=0;k<2;k++)printf(" rms %.4g max %.4g",(double)real_sqrt(err[k]/norm[k]),(double)max[k]);puts("");fflush(stdout);
fclose(input);camb_dark_energy_release(&model.dark_energy);
}}
