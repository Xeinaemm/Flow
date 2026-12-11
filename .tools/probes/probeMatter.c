#include <cmb/cmb_ini.h>
#include <camb/camb_angular_transfer.h>
#include <flow_real_io.h>
#include <equations.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
int main(int argc,char **argv){
 if(argc<2)return 2;
 cmb_ini_t *m=cmb_ini_read(argv[1],stderr);
 if(!m||!m->projection.transfer)return 1;
 const camb_transfer_request_t *r=&m->transfer;
 cmb_cosmology_t c=m->options.cosmology;
 real_t boost=c.accuracy,max=r->k_max_h_mpc*equation_reduced_hubble(c.hubble);
 int mixed=m->scalars;
 if(!mixed){c.tau=0.;c.fast_polarization=1;}
 size_t n=policy_constants.cmb_history.standard_node_count,early=policy_constants.cmb_history.early_prefix_count;
 cmb_history_t h={0};camb_axis_t axis={0};camb_sampling_t grid={0};
 if(cmb_history_build_early(&c,n,policy_constants.cmb_history.minimum_initial_a,early,&h))return 3;
 h.high_precision_transfer=m->projection.high_precision_transfer;
 h.accurate_massive_transfer=r->accurate_massive;
 h.radiation=mixed?CAMB_RADIATION_CMB:CAMB_RADIATION_TRANSFER;
 h.integrate_massive=m->projection.integrate_massive;
 if(cmb_history_set_mode_range(&h,max,boost))return 4;
 if(mixed&&camb_scalar_sampling(&h,m->projection.lens_lmax,m->projection.camb_max_k_eta,boost,&grid))return 5;
 if(camb_transfer_sampling(&h,mixed?&grid.source_k:NULL,max,boost,h.high_precision_transfer,r->per_log,&axis))return 6;
 size_t count=axis.count;
 camb_transfer_output_t output={.k=&axis,.count=r->count,.redshift=r->redshift,.transfer=malloc(count*r->count*sizeof(camb_matter_transfer_t))};
 camb_sampled_transfer_t *sources=mixed?calloc(grid.time.count*grid.source_k.count,sizeof*sources):NULL;
 if(camb_scalar_source_outputs(&c,&h,mixed?&grid:NULL,m->options.scalar_initial,argc>2?atoi(argv[2]):1,NULL,sources,&output))return 7;
 for(size_t j=0;j<r->count;j++){
  for(size_t i=0;i<count;i++){
   real_t k=axis.points[i],p=REAL_C(2.1e-9)*real_pow(k/REAL_C(.05),-REAL_C(.035));
   transfer_power_t power={.scalar=p,.gr_scalar=p};camb_matter_transfer_t t=output.transfer[j*count+i];camb_matter_power_t linear;
   if(camb_matter_linear_power(k,&t,&power,&linear))return 8;
   printf("%zu %s %s %s %s 0 0 0 %s",j,REAL_TEXT(k),REAL_TEXT(linear.total),REAL_TEXT(linear.non_neutrino),REAL_TEXT(linear.density_velocity),REAL_TEXT(k/REAL_C(.674)));
   real_t data[]={t.cdm,t.baryon,t.photon,t.massless,t.massive,t.total,t.non_neutrino,t.total_de,t.k2_weyl,t.newtonian_cdm_velocity,t.newtonian_baryon_velocity,t.baryon_cdm_velocity};
   for(int a=0;a<12;a++)printf(" %s",REAL_TEXT(data[a]/(k*k)));
   puts("");
  }
 }
 free(sources);free(output.transfer);camb_axis_release(&axis);camb_sampling_release(&grid);cmb_history_release(&h);cmb_ini_free(m);
}
