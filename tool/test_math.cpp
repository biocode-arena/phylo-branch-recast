#define main treebuild_program_main
#include "main.cpp"
#undef main
#include <cassert>

static double scalarLikelihood(Alignment&a,Tree&t,Model&m){
 vector<array<double,1600>>mat(t.v.size());for(int i=0;i<(int)t.v.size();i++)mat[i]=m.matrix(t.v[i].t);
 double total=0;
 for(int site=0;site<a.L;site++){
  double sum=0;
  for(int c=0;c<m.C;c++){
   function<vector<double>(int)>calc=[&](int u){
    vector<double>raw(m.S,1),out(m.S,0);
    if(u<a.n){uint32_t mask=m.codeMask[a.x[u][site]];for(int s=0;s<m.S;s++)raw[s]=(mask&(1u<<s))?1:0;}
    else{auto x=calc(t.v[u].a),y=calc(t.v[u].b);for(int s=0;s<m.S;s++)raw[s]=x[s]*y[s];}
    for(int s=0;s<m.S;s++)for(int j=0;j<m.S;j++)out[s]+=mat[u][(c*m.S+s)*m.S+j]*raw[j];return out;
   };
   auto q=calc(t.root);for(int s=0;s<m.S;s++)if(m.codeMask[a.x[0][site]]&(1u<<s))sum+=m.pi[s]*q[s]/m.C;
  }
  total+=log(sum);
 }return total;
}
int main(int argc,char**argv){
 if(argc<2||argc>3)return 2;nthreads=1;omp_set_num_threads(1);
 Alignment a;a.read(argv[1]);Model m(a);
 if(argc==3){
  Tree one(a.n),many(a.n);{Distances d(a,m);one=d.nj();}omp_set_num_threads(max(1,atoi(argv[2])));{Distances d(a,m);many=d.nj();}
  assert(one.root==many.root&&one.v.size()==many.v.size());for(int i=0;i<(int)one.v.size();i++){assert(one.v[i].p==many.v[i].p&&one.v[i].a==many.v[i].a&&one.v[i].b==many.v[i].b&&one.v[i].t==many.v[i].t);}
  cerr<<"serial and parallel joining agree exactly\n";return 0;
 }
 for(double alpha:{.06,.2,.7,1.,8.,12.}){m.setalpha(alpha);double sum=0;for(double r:m.rates){assert(r>0);sum+=r;}assert(abs(sum-4)<1e-8);}
 m.setalpha(.7);
 for(double t:{0.,1e-6,.1,1.,8.}){auto p=m.matrix(t);for(int c=0;c<m.C;c++)for(int i=0;i<m.S;i++){double z=0;for(int j=0;j<m.S;j++){z+=p[(c*m.S+i)*m.S+j];assert(abs(m.pi[i]*p[(c*m.S+i)*m.S+j]-m.pi[j]*p[(c*m.S+j)*m.S+i])<1e-12);}assert(abs(z-1)<1e-10);}}
 Distances d(a,m);Tree t=d.nj();Engine e(a,t,m);
 double ll=e.likelihood(),reference=scalarLikelihood(a,t,m);cerr<<"reference "<<setprecision(12)<<reference<<" cached "<<ll<<" difference "<<ll-reference<<"\n";assert(abs(ll-reference)<a.n*a.L*1e-7);
 Msg raw,zero;e.raw(t.root,raw);e.leaf(0,0,zero);Engine::Coeff q;e.coefficients(raw,zero,q);
 double len=t.v[t.root].t,h=1e-4;auto f=e.eval(q,len),fp=e.eval(q,len+h),fm=e.eval(q,len-h);
 assert(abs(f[0]-ll)<a.n*a.L*1e-7);assert(abs(f[1]-(fp[0]-fm[0])/(2*h))<.03);assert(abs(f[2]-(fp[0]+fm[0]-2*f[0])/(h*h))<.1);
 for(int i=0;i<3;i++){double prev=ll;ll=e.sweep(true,true);reference=scalarLikelihood(a,t,m);cerr<<"optimized "<<ll<<" scalar "<<reference<<" delta "<<ll-prev<<"\n";assert(e.pending[t.root]==0);assert(accumulate(e.nniDone.begin(),e.nniDone.end(),0)==a.n-3);assert(ll>=prev-.005);assert(abs(ll-reference)<a.n*a.L*1e-7);}
 if(m.S==20){Model saved=m;m.pi.assign(lg_freq,lg_freq+20);double sum=accumulate(m.pi.begin(),m.pi.end(),0.);for(double&x:m.pi)x/=sum;m.update();double changed=e.likelihood(),scalar=scalarLikelihood(a,t,m);assert(abs(changed-scalar)<a.n*a.L*1e-7);m=move(saved);ll=e.likelihood();}
 vector<double>g(t.v.size(),0),hh(t.v.size(),0);double blocked=0;
 for(int offset=0;offset<a.L;offset+=113){Engine block(a,t,m,min(113,a.L-offset),offset,false);blocked+=block.gather(&g,&hh,nullptr);}
 assert(abs(blocked-ll)<a.n*a.L*1e-7);
 int edge=1;for(int u=1;u<(int)t.v.size();u++)if(t.v[u].p>=0&&t.v[u].t>.05&&t.v[u].t<2){edge=u;break;}double oldlen=t.v[edge].t,step=1e-5;t.v[edge].t=oldlen+step;double plus=scalarLikelihood(a,t,m);t.v[edge].t=oldlen-step;double minus=scalarLikelihood(a,t,m);t.v[edge].t=oldlen;
 cerr<<"blocked derivative "<<g[edge]<<" finite difference "<<(plus-minus)/(2*step)<<"\n";
 assert(abs(g[edge]-(plus-minus)/(2*step))<.02);
 auto candidates=e.candidates();
 if(!candidates.empty()){
  vector<Engine::NniScore>one={candidates[0]},blockedNNI=one;e.gather(nullptr,nullptr,&one);
  for(int offset=0;offset<a.L;offset+=113){Engine block(a,t,m,min(113,a.L-offset),offset,false);block.gather(nullptr,nullptr,&blockedNNI);}
  for(int w=0;w<2;w++)for(int k=0;k<Engine::NGRID;k++)assert(abs(one[0].scores[w][k]-blockedNNI[0].scores[w][k])<a.n*a.L*1e-7);
  Tree saved=t;int p=one[0].p,x=one[0].x,sib=t.v[p].a==x?t.v[p].b:t.v[p].a,c=t.v[x].a;
  if(t.v[p].a==sib)t.v[p].a=c;else t.v[p].b=c;t.v[x].a=sib;t.v[c].p=p;t.v[sib].p=x;t.v[x].t=one[0].times[6];
  reference=scalarLikelihood(a,t,m);assert(abs(reference-one[0].scores[0][6])<a.n*a.L*1e-7);t=saved;e.likelihood();
 }
 double prev=ll;ll=e.sprsweep(3);reference=scalarLikelihood(a,t,m);cerr<<"SPR "<<ll<<" scalar "<<reference<<" delta "<<ll-prev<<"\n";assert(ll>=prev-.005);assert(abs(ll-reference)<a.n*a.L*1e-7);
 cerr<<"mathematical checks passed\n";
}
