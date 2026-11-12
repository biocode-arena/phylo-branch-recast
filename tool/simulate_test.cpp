#define main treebuild_program_main
#include "main.cpp"
#undef main

// A reproducible test alignment generated under LG+G4. No tree file is read
// or written, and this helper is not part of the inference execution path.
int main(int argc,char**argv){
 if(argc!=2)return 2;omp_set_num_threads(1);
 Alignment a;a.n=a.inputN=60;a.L=800;a.S=20;a.numCodes=24;
 a.codeMask.fill((1u<<20)-1);for(int i=0;i<20;i++)a.codeMask[i]=1u<<i;
 a.codeMask[21]=(1u<<2)|(1u<<3);a.codeMask[22]=(1u<<5)|(1u<<6);a.codeMask[23]=(1u<<9)|(1u<<10);
 a.freq.assign(lg_freq,lg_freq+20);double z=accumulate(a.freq.begin(),a.freq.end(),0.);for(double&x:a.freq)x/=z;
 Model m(a);m.setalpha(.7);mt19937_64 rng(9881);uniform_real_distribution<double>uniform(0,1);exponential_distribution<double>length(1/.12);
 struct SimNode{int left=-1,right=-1;double t=0;};vector<SimNode>v(2*a.n-1);int next=a.n;
 function<int(int,int)>build=[&](int lo,int hi){if(hi-lo==1)return lo;int u=next++,mid=(lo+hi)/2;v[u].left=build(lo,mid);v[u].right=build(mid,hi);v[v[u].left].t=.04+length(rng);v[v[u].right].t=.04+length(rng);return u;};int root=build(0,a.n);
 vector<array<double,1600>>mat(v.size());for(int u=0;u<(int)v.size();u++)mat[u]=m.matrix(v[u].t);
 string alphabet="ARNDCQEGHILKMFPSTWYV";vector<string>seq(a.n,string(a.L,'-'));
 auto draw=[&](const double*p){double u=uniform(rng),s=0.;for(int j=0;j<20;j++){s+=p[j];if(u<=s)return j;}return 19;};
 for(int site=0;site<a.L;site++){
  int category=rng()%4,state=draw(m.pi.data());
  function<void(int,int)>evolve=[&](int u,int s){if(u<a.n){seq[u][site]=alphabet[s];return;}for(int child:{v[u].left,v[u].right})evolve(child,draw(&mat[child][(category*20+s)*20]));};evolve(root,state);
 }
 ofstream out(argv[1]);if(!out)return 1;
 for(int i=0;i<a.n;i++){for(int j=0;j<a.L;j+=20)if(uniform(rng)<.45)for(int k=j;k<min(a.L,j+20);k++)seq[i][k]='-';out<<">lg_sim_"<<i<<'\n'<<seq[i]<<'\n';}
}
