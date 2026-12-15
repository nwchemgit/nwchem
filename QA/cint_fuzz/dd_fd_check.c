/*
 * Checks nwccint_eri3dd and nwccint_eri2dd (the 3c and 2c second
 * derivatives, which no NWChem module reaches) against central finite
 * differences of nwccint_eri3 / nwccint_eri2, for all ten centre pairs of
 * the 78-component layout.  The error must fall by 4 when h is halved.
 *
 *   L=src/NWints/libcint
 *   gcc -O1 -I$L/source -I$L/libcint_source/libcint_install/include \
 *       QA/cint_fuzz/dd_fd_check.c \
 *       $L/libcint_source/libcint_install/lib/libcint.a -lquadmath -lm
 */
#include "nwccint.c"
/* shells: l, nprim, nctr, centre */
typedef struct { int l,np,nc; double e[3], c[6]; } Sh;
static Sh S[3] = {
 {2,2,1,{1.3,0.4},{0.7,0.5}},
 {1,3,2,{2.1,0.9,0.3},{0.4,0.5,0.3, 0.2,-0.4,0.6}},
 {3,1,1,{0.8},{1.0}}};
static double R[3][3] = {{0.1,0.2,-0.3},{1.1,-0.4,0.5},{-0.7,0.9,0.6}};
static void build(double (*P)[3], int *id){
  int k; nwccint_reset();
  for(k=0;k<3;k++) id[k]=nwccint_shell(S[k].l,S[k].np,S[k].nc,S[k].e,S[k].c,P[k][0],P[k][1],P[k][2]);
  nwccint_commit();
}
/* centre slots: 3c (a|bc): A=sh0 B=none C=sh1 D=sh2. 2c (a|b): A=sh0 C=sh2' */
int main(void){
  int id[3]; double P[3][3]; int n3,n2,i,p,q,mu,nu; double h=2e-3;
  double *ana3,*ana2;
  build(R,id);
  n3=nwccint_ncart(id[0])*nwccint_ncart(id[1])*nwccint_ncart(id[2]);
  n2=nwccint_ncart(id[0])*nwccint_ncart(id[2]);
  ana3=malloc(78*n3*8); ana2=malloc(78*n2*8);
  nwccint_eri3dd(id[0],id[1],id[2],ana3);
  nwccint_eri2dd(id[0],id[2],ana2);
  /* map slot->shell for 3c: A->0, C->1, D->2 ; 2c: A->0, C->2 */
  int slot3[4]={0,-1,1,2}, slot2[4]={0,-1,2,-1};
  double maxerr3=0,maxv3=0,maxerr2=0,maxv2=0;
  int which;
  for(which=0;which<2;which++){
    int *slot = which?slot2:slot3; int n = which?n2:n3; double *ana= which?ana2:ana3;
    double *f=malloc(n*8*4), *fd=malloc(n*8);
    int blk=0;
    for(p=0;p<4;p++) for(q=p;q<4;q++) for(mu=0;mu<3;mu++) for(nu=(p==q?mu:0);nu<3;nu++,blk++){
      int sp=slot[p], sq=slot[q]; double *a=ana+(size_t)blk*n;
      for(i=0;i<n;i++) fd[i]=0;
      if(sp>=0&&sq>=0){
        int s1,s2;
        for(s1=-1;s1<=1;s1+=2) for(s2=-1;s2<=1;s2+=2){
          memcpy(P,R,sizeof P); P[sp][mu]+=s1*h; P[sq][nu]+=s2*h;
          build(P,id);
          if(which) nwccint_eri2(id[0],id[2],f); else nwccint_eri3(id[0],id[1],id[2],f);
          for(i=0;i<n;i++) fd[i]+=s1*s2*f[i]/(4*h*h);
        }
      }
      for(i=0;i<n;i++){ double e=fabs(a[i]-fd[i]); if(which){if(e>maxerr2)maxerr2=e; if(fabs(fd[i])>maxv2)maxv2=fabs(fd[i]);} else {if(e>maxerr3)maxerr3=e; if(fabs(fd[i])>maxv3)maxv3=fabs(fd[i]);} }
    }
    free(f);free(fd);
  }
  printf("3c: max|err| %.3e  max|val| %.3e\n2c: max|err| %.3e  max|val| %.3e\n",maxerr3,maxv3,maxerr2,maxv2);
  return 0;
}
