#include <cmb/cmb_ini.h>
#include <camb/camb_sampling.h>
#include <flow_real_io.h>
#include <equations.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
int main(int argc,char **argv){
 if(argc<2)return 2;
 cmb_ini_t *m=cmb_ini_read("tests/reference/camb166.ini",stderr); if(!m)return 1;
 for(int arg=1;arg<argc;arg++){
   real_t boost=strstr(argv[arg],"Dense")?2.:1.;
   unsigned per=strstr(argv[arg],"Log")?8:0;
   int precision=per||boost>1||strstr(argv[arg],"Mid"),mixed=strstr(argv[arg],"Mixed")!=NULL;
   real_t max=REAL_C(.674)*boost;
   cmb_cosmology_t c=m->options.cosmology;
   c.accuracy=boost;c.hierarchy_boost=boost;
   if(!mixed){c.tau=0.;c.fast_polarization=1;}
   size_t n=policy_constants.cmb_history.standard_node_count,early=policy_constants.cmb_history.early_prefix_count;
   cmb_history_t h={0};camb_axis_t axis={0};camb_sampling_t grid={0};
   if(cmb_history_build_early(&c,n,policy_constants.cmb_history.minimum_initial_a,early,&h))return 3;
   if(cmb_history_set_mode_range(&h,max,boost))return 4;
   if(mixed&&camb_scalar_sampling(&h,300,800.,boost,&grid))return 5;
   if(camb_transfer_sampling(&h,mixed?&grid.source_k:NULL,max,boost,precision,per,&axis))return 6;
   printf("%s nodes %zu start %s\n",argv[arg],axis.count,REAL_TEXT(h.times.start));
   FILE *f=fopen(argv[arg],"r");if(!f)return 7;
   real_t maxerr=0.,v[21];int pos=-1;
   char line[2048];
   for(size_t i=0;i<axis.count;i++){
    if(!fgets(line,sizeof line,f)||real_read_row(line,v,21)!=21||v[0]!=0){printf("missing %zu\n",i);break;}
    real_t e=real_fabs(axis.points[i]/v[1]-1.);
    if(e>maxerr){maxerr=e;pos=(int)i;}
    if(e>REAL_C(.0001)&&pos==(int)i&&i<30)printf("i=%zu err=%s\n",i,REAL_TEXT(e));
   }
   printf("worst %s at %d\n",REAL_TEXT(maxerr),pos);
   fclose(f);
   camb_axis_release(&axis);camb_sampling_release(&grid);cmb_history_release(&h);
 }
 cmb_ini_free(m);
}
