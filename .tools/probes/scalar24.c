/* Offline comparison only; input is the binary64 CAMB transfer export. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <camb/camb_angular_transfer.h>
#include <camb/camb_parallel.h>
#include <helpers/real_io.h>
#include <equations.h>
#include <helpers/test_camb_reference.h>
#define CHECK(c) do{ if(!(c)){ fprintf(stderr,"failure line %d: %s\n",__LINE__,#c);return 1;}}while(0)
static void report(void *ctx,const char *name,size_t n,size_t total){
  if (n==0||n==total||n%20==0) {fprintf(stderr,"%s %zu/%zu\n",name,n,total);fflush(stderr);}
}
static const char *number(real_t a) {
  static char x[48][72];static int i=0;
  char *v=x[i++%48];
  quadmath_snprintf(v,72,"%.9Qg",a);return v;
}
int main(int argc, char **argv){
  CHECK(argc>=6);
  char path[1024];const char *id=argv[1];
  int last=atoi(argv[2]),workers=atoi(argv[5]); real_t phase=atoi(argv[3]),boost=atoi(argv[4]);
  const camb_progress_t p={.report=report};camb_bind_progress(&p);
  cmb_cosmology_t c=camb_reference_cosmology(REAL_C(.054),REAL_C(.06));
  real_t omk=argc>6?strtoflt128(argv[6],NULL):0.;
  if(argc>7)c.sum_mnu=strtoflt128(argv[7],NULL);
  c.accuracy=boost;
  cmb_history_t h={0};camb_sampling_t grid={0};
  CHECK(!camb_cmb_history_build_curved_early(&c,omk,-1.,0.,data.cmb_history.standard_node_count,
                      data.cmb_history.minimum_initial_a,
                      data.cmb_history.early_prefix_count,NULL,&h));
  h.radiation=CAMB_RADIATION_CMB;
  real_t today=h.background[h.count-1].eta;
  CHECK(!cmb_history_set_mode_range(&h,phase/equation_transverse_distance(h.spatial_curvature,today),boost));
  CHECK(!camb_sampling_init(&h,CAMB_SCALAR,last,phase,boost,&grid));
  size_t nl=grid.ell_count,nk=grid.integration_k.count,nt=grid.time.count,nsrc=grid.source_k.count;
  printf("%s today=%s eta=%s %s %s cutoff=%s nl=%zu nk=%zu nt=%zu nsrc=%zu\n",id,number(today),number(h.times.start),number(h.times.peak),number(h.times.end),number(grid.source_cutoff),nl,nk,nt,nsrc);fflush(stdout);
  snprintf(path,sizeof path,"reference/exports/%s-transfer.bin",id);
  FILE *in=fopen(path,"rb");CHECK(in);
  int dims[2];CHECK(fread(dims,4,2,in)==2);
  if(dims[0]!=nl||dims[1]!=nk){fprintf(stderr,"expected %d %d\n",dims[0],dims[1]);return 2;}
  int *ell=calloc(nl,sizeof *ell);double *q=calloc(nk,sizeof *q),*values=calloc(3*nl*nk,sizeof *values);
  CHECK(fread(ell,4,nl,in)==nl);CHECK(fread(q,8,nk,in)==nk);CHECK(fread(values,sizeof *values,3*nl*nk,in)==3*nl*nk);fclose(in);
  for(size_t j=0;j<nl;++j)CHECK(ell[j]==grid.ell[j]);
  real_t dq=0.;
  for(size_t i=0;i<nk;++i)dq=real_fmax(dq,real_fabs(grid.integration_k.points[i]/q[i]-1.));
  printf("max relative dq %s\n",number(dq));fflush(stdout);
  real_t d=grid.transverse_distance,r=real_sqrt(real_fabs(h.spatial_curvature));
  printf("D=%s scale=%s rootK=%s q0=%s qmax=%s source0=%s source1=%s sourcemax=%s\n",number(d),number(d/today),number(r),number(q[0]),number(q[nk-1]),number(grid.source_k.points[0]),number(grid.source_k.points[1]),number(grid.source_k.points[nsrc-1]));
  if(workers==0)return 0;
  camb_sampled_transfer_t *sources=calloc(nsrc*nt,sizeof *sources),*transfer=calloc(nk*nl,sizeof *transfer);
  CHECK(sources&&transfer);
  const char *cache_dir=getenv("FLOW_PROBE_CACHE");
  CHECK(cache_dir && snprintf(path,sizeof path,"%s/%s-sources24b.bin",cache_dir,id)<(int)sizeof path);
  FILE *cache=fopen(path,"rb");
  if(cache){CHECK(fread(sources,sizeof *sources,nsrc*nt,cache)==nsrc*nt);CHECK(fgetc(cache)==EOF);fclose(cache);}
  else{
    CHECK(!camb_scalar_source_table(&c,&h,&grid,NULL,workers,sources));
    FILE *cacheout=fopen(path,"wb");CHECK(cacheout);
    CHECK(fwrite(sources,sizeof *sources,nsrc*nt,cacheout)==nsrc*nt);CHECK(!fclose(cacheout));
  }
  if(getenv("SAVE_ONLY"))return 0;
  CHECK(!camb_sampled_transfers(&grid,sources,workers,transfer));
  snprintf(path,sizeof path,"results/curved/%s-peaks.dat",id);FILE *peaks=fopen(path,"w");CHECK(peaks);
  for(int ch=0;ch<3;++ch){
    real_t err=0.,scale=0.,largest=0.,maxratio=0.,maxdelta=0.;size_t jl=0,il=0;
    for(size_t j=0;j<nl;++j){
      real_t max=0.,large=0.;size_t ip=0,ix=0;
      for(size_t i=0;i<nk;++i){
        size_t pos=i*nl+j;
        const camb_sampled_transfer_t *s=transfer+pos;
        real_t value=ch==0?s->temperature:ch==1?s->electric:s->magnetic;
        real_t ref=values[3*pos+ch],delta=real_fabs(value-ref);
        err+=delta*delta;scale+=ref*ref;
        if(real_fabs(ref)>max){max=real_fabs(ref);ip=i;}
        if(delta>large){large=delta;ix=i;}
      }
      if(max>0&&large/max>maxratio){maxratio=large/max;jl=j;il=ix;}
      if(large>largest)largest=large;
      size_t pos=ip*nl+j;
      const camb_sampled_transfer_t *s=transfer+pos;
      real_t value=ch==0?s->temperature:ch==1?s->electric:s->magnetic;
      real_t ref=values[3*pos+ch];
      if(real_fabs(value/ref-1)>maxdelta)maxdelta=real_fabs(value/ref-1);
      fprintf(peaks,"%d %d %zu %.17g %.17g %s %s %s\n",ell[j],ch,ip,q[ip],values[3*pos+ch],number(value),number(value/ref-1),number(large/max));
    }
    printf("transfers %d rms %s max/peak %s l=%d k=%s largestAbs %s peakErr %s\n",ch,number(real_sqrt(err/scale)),number(maxratio),ell[jl],number(q[il]),number(largest),number(maxdelta));
  }
  fclose(peaks);fflush(stdout);
  transfer_power_t *power=calloc(nk,sizeof *power);angular_result_t *result=calloc(last-1,sizeof *result);
  for(size_t i=0;i<nk;++i){
    real_t ratio=equation_scalar_wavenumber(grid.integration_k.points[i],h.spatial_curvature)/REAL_C(.05);
    power[i].gr_scalar=power[i].scalar=REAL_C(2.1e-9)*real_pow(ratio,-REAL_C(.035));
  }
  camb_lensing_power_t *potential=calloc(last-1,sizeof *potential);
  CHECK(potential);
  CHECK(!camb_sampled_spectra(&grid,transfer,power,c.temperature,result,potential));
  cmb_point_t *rows=calloc(2*(last+1),sizeof *rows);
  int output=camb_sampling_lensed_endpoint(&grid);
  printf("lensed endpoint %d\n",output);
  CHECK(rows&&output>=2);
  camb_scalar_run_t run={.workers=workers,.sampled_lensing=1};
  CHECK(!camb_scalar_remap(&c,result,potential,last,output,0,1.,rows,rows+last+1,run));
  snprintf(path,sizeof path,"results/curved/%s-flow.dat",id);
  FILE *out=fopen(path,"w");CHECK(out);
  real_t unit=equation_cmb_microkelvin(c.temperature);
  for(int l=2;l<=last;++l){
    angular_power_t a=result[l-2].gr_dl;
    camb_lensing_power_t *p=potential+l-2;
    real_t dl=equation_cl_to_dl(l),lens=equation_lens_potential_weight(l),cross=real_sqrt(lens*dl)*unit;
    fprintf(out,"%d %s %s 0 %s %s %s %s %s %s %s %s\n",l,REAL_TEXT(a.tt),REAL_TEXT(a.ee),REAL_TEXT(a.te),
      REAL_TEXT(lens*p->gr_phi_phi),REAL_TEXT(cross*p->cross.gr_phi_t),REAL_TEXT(cross*p->cross.gr_phi_e),
      REAL_TEXT(dl*rows[l].tt),REAL_TEXT(dl*rows[l].ee),REAL_TEXT(dl*rows[l].bb),REAL_TEXT(dl*rows[l].te));
  }
  fclose(out);free(potential);free(rows);
  free(power);free(result);free(sources);free(transfer);free(ell);free(q);free(values);
  camb_sampling_release(&grid);cmb_history_release(&h);
  return 0;
}
