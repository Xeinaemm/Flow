#include <flow_real_io.h>
#include <equations.h>
#include <string.h>
#include <stdlib.h>

enum {TT, EE, BB, TE, PP, PT, PE, nch, capacity=ANGULAR_GRID_MAX_ELL+1};
static const char *names[nch]={"tt","ee","bb","te","phi_phi","gr_phi_t","gr_phi_e"};
static real_t ref[capacity][nch], result[capacity][nch], err[capacity],unlensed[capacity][2];
static int compare(const void *p, const void *q) {
 real_t a=*(const real_t *)p,b=*(const real_t *)q;
 return (a>b)-(a<b);
}
static real_t get_member(char *line,const char *name) {
 char field[80]; snprintf(field,sizeof field,"\"%s\":",name);
 char *ptr=strstr(line,field); if(!ptr)return NAN;
 char *end;real_t x=real_parse(ptr+strlen(field),&end);if(*end!=',' && *end!='}')return NAN;
 return x;
}
int main(int argc,char **argv){
 char line[8192];
 if(argc<5)return 2;
 int first=atoi(argv[3]), last=atoi(argv[4]), raw=argc>5?atoi(argv[5]):0;
 if(first<2||last<first||last>=capacity)return 2;
 FILE *f=fopen(argv[1],"r");if(!f)return 3;
 for(int l=2;l<=last;l++){
   real_t v[12];
   int n=!fgets(line,sizeof line,f)?0:real_read_row(line,v,12);
   if(n<(raw?8:12) || v[0]!=l){fprintf(stderr,"bad reference ell=%d\n",l);return 4;}
   for(int a=TT;a<nch;a++)ref[l][a]=v[(a<PP&&!raw?8:1)+a];
   for(int a=0;a<2;a++)unlensed[l][a]=v[a+1];
 }
 fclose(f);
 f=fopen(argv[2],"r"); if(!f)return 5;
 int next=2,crossNext=2;
 while(fgets(line,sizeof line,f)){
   int cross=strstr(line,"\"event\":\"cmb_lens_cross\"")!=NULL;
   if(!cross&&(!strstr(line,"\"event\":\"cmb_point\"") ||!strstr(line,"\"solution\":\"gr\"")))continue;
   real_t ell=get_member(line,"ell"); if(!real_isfinite(ell)||ell>=capacity||ell<2)return 6;
   int l=(int)ell;
   if(l!=(cross?crossNext++:next++))return 7;
   real_t L=equation_ell_factor(ell),scale=equation_cl_to_dl(ell);
   for(int a=cross?PT:TT;a<(cross?nch:PT);a++){
      real_t x=get_member(line,names[a]);
      if(!real_isfinite(x))return 8;
      result[l][a]=x*scale*(a<PP?1.:a==PP?L:real_sqrt(L));
   }
 }
 fclose(f);
 if(next<=last||crossNext<=last){fprintf(stderr,"got %d %d need %d\n",next,crossNext,last);return 9;}
 puts("channel,rmsPct,medianPct,p95Pct,maxPct,ell,reference,flow");
 const real_t percent=100.;
 for(int a=0;a<nch;a++){
   if(a==BB&&raw)continue;
   int peak=first,n=0;
   real_t maxerr=-1.,rms=0.,norm=0.;
   for(int ell=first;ell<=last;ell++){
     real_t *v=ref[ell],error=real_fabs(result[ell][a]-v[a]);
     real_t scale=a==TE?real_sqrt(v[TT]*v[EE]):a>=PT?real_sqrt(v[PP]*unlensed[ell][a-PT]):real_fabs(v[a]);
     if(!(scale>0.)){fprintf(stderr,"bad scale %d %d\n",ell,a);return 10;}
     err[n]=percent*error/scale;
     if(err[n]>maxerr){peak=ell;maxerr=err[n];}
     n++;
     rms+=error*error;norm+=v[a]*v[a];
   }
   qsort(err,n,sizeof *err,compare);
   real_t median=(err[n/2]+err[(n-1)/2])/2.;
   printf("%s,%s,%s,%s,%s,%d,%s,%s\n",names[a],REAL_TEXT(percent*real_sqrt(rms/norm)),REAL_TEXT(median),REAL_TEXT(err[(95*n-1)/100]),REAL_TEXT(maxerr),peak,REAL_TEXT(ref[peak][a]),REAL_TEXT(result[peak][a]));
 }
 return 0;
}
