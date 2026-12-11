#include <camb/camb_time_evolution.h>
#include <flow_real_io.h>
#include <stdlib.h>
#include <string.h>
#include "camb_reference.h"
int main(int argc,char **argv){
const char *models[]={"cold","sound","ppf","table","cross","axion"};
for(int j=0;j<6;++j) {
const char *name=models[j]; if(argc>1&&strcmp(name,argv[1]))continue;
cmb_cosmology_t c=camb_reference_cosmology(REAL_C(.054),REAL_C(.06));c.accuracy=2.;
cmb_history_t h={0};
char file[256];snprintf(file,sizeof file,"reference/exports/de-%s-ref.dat",name);
FILE *input=fopen(file,"r");char header[256];fgets(header,sizeof header,input);
camb_dark_energy_options_t de={.kind=j<2?CAMB_DE_FLUID:j==2?CAMB_DE_PPF:j==5?CAMB_DE_AXION:CAMB_DE_AUTO,.sound_speed2=j==1||j==3?REAL_C(.08):j==0?0.:1.,.axion={.5,REAL_C(.05),3000,2.5}};
if(j==3||j==4){FILE *t=fopen(j==3?"reference/exports/fluid-w.dat":"reference/exports/crossing-w.dat","r");de.table=camb_dark_energy_table_read(t);fclose(t);if(!de.table)return 2;}
c.dark_energy=&de;
real_t w=j<3?-REAL_C(.8):-1.,wa=j<3?REAL_C(.15):0.;
printf("model %s\n",name);fflush(stdout);
if(camb_cmb_history_build_cpl(&c,w,wa,policy_constants.cmb_history.standard_node_count,policy_constants.cmb_history.minimum_initial_a,policy_constants.cmb_history.early_prefix_count,&h)){puts("history failed");return 1;}
h.radiation=CAMB_RADIATION_CMB;
if(cmb_history_set_mode_range(&h,REAL_C(18000.)/h.background[h.count-1].eta,c.accuracy))return 1;
enum {m=5, columns=11};
real_t max[columns]={0},rms[columns]={0},norm[columns]={0};
for(int mode=0;mode<3;++mode){
real_t k,t[m],exp[m][columns];camb_time_sample_t rows[m];
for(int i=0;i<m;++i){
if(real_read(input,&k)||real_read(input,&t[i]))return 1;
for(int p=0;p<columns;++p)if(real_read(input,&exp[i][p]))return 1;
}
if(camb_scalar_time_evolution_at(&c,&h,k,NULL,.5,t,m,rows)){puts("time failed");return 1;}
for(int i=0;i<m;++i){
camb_time_sample_t r=rows[i];camb_matter_transfer_t a=r.transfer;
real_t actual[]={r.a,r.conformal_hubble,a.cdm,a.baryon,a.total,a.total_de,a.k2_weyl,r.growth,r.temperature_source,r.polarization_source,r.lensing_source};
for(int p=0;p<columns;++p){
real_t diff=actual[p]-exp[i][p];max[p]=real_fmax(max[p],real_fabs(diff/exp[i][p]));rms[p]+=diff*diff;norm[p]+=exp[i][p]*exp[i][p];}
}
}
printf("max");for(int p=0;p<columns;++p)printf(" %.4g",(double)max[p]);printf("\nrms");for(int p=0;p<columns;++p)printf(" %.4g",(double)real_sqrt(rms[p]/norm[p]));puts("");fflush(stdout);
cmb_history_release(&h);camb_dark_energy_table_free((void*)de.table);fclose(input);
}
}
