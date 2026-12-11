#include <helpers/real_io.h>
#include <errno.h>
int main(void) {
 const real_t values[]={REAL_TRUE_MIN,-REAL_TRUE_MIN,REAL_MIN,real_nextafter(REAL_MIN,0.),REAL_MAX,-0.,1.};
 for(int i=0;i<7;i++){
  const char *s=REAL_TEXT(values[i]);char *end;
  errno=0;real_t x=real_parse(s,&end),y=0.; int e=errno;int n=real_read_row(s,&y,1);
  printf("%s equal=%d errno=%d fields=%d same=%d\n",s,values[i]==x,e,n,values[i]==y);
 }
 return 0;
}
