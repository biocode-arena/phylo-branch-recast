#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <sys/resource.h>
#include <omp.h>
using namespace std;
using Clock=chrono::steady_clock;
static auto began=Clock::now();
static double elapsed(){return chrono::duration<double>(Clock::now()-began).count();}
static int nthreads=1;
static int parThreshold=128;
static double timeLimit=6600.;
static double hardLimit=6900.;
struct BudgetStop{};
static void checkBudget(){if(elapsed()>hardLimit)throw BudgetStop{};}
static bool timeAvailable(double reserve=0){return elapsed()+reserve<timeLimit;}
static constexpr double MINBR=1e-6, MAXBR=8.0;

// Reuse short-lived conditional vectors between local likelihood operations.
struct BufferPool {
 unordered_map<size_t,vector<void*>>freeLists;size_t cached=0;
 void*allocate(size_t bytes){bytes=(bytes+63)&~size_t(63);auto&v=freeLists[bytes];if(!v.empty()){void*p=v.back();v.pop_back();cached-=bytes;return p;}void*p=nullptr;if(posix_memalign(&p,64,max(size_t(64),bytes)))throw bad_alloc();return p;}
 void release(void*p,size_t bytes){if(!p)return;bytes=(bytes+63)&~size_t(63);if(cached+bytes<=256*size_t(1024)*1024){freeLists[bytes].push_back(p);cached+=bytes;}else free(p);}
 ~BufferPool(){for(auto&entry:freeLists)for(void*p:entry.second)free(p);}
};
static BufferPool&bufferPool(){static BufferPool pool;return pool;}
template<class T>struct CacheAllocator{
 using value_type=T;
 CacheAllocator()=default;template<class U>CacheAllocator(const CacheAllocator<U>&){}
 T*allocate(size_t n){return static_cast<T*>(bufferPool().allocate(n*sizeof(T)));}
 void deallocate(T*p,size_t n){bufferPool().release(p,n*sizeof(T));}
 template<class U>bool operator==(const CacheAllocator<U>&)const{return true;}
 template<class U>bool operator!=(const CacheAllocator<U>&)const{return false;}
};

struct Alignment {
 int n=0,L=0,S=4,inputN=0;
 int numCodes=5;array<uint32_t,32>codeMask{};
 vector<string> names,seq;
 vector<vector<string>>aliases;
 vector<vector<uint8_t>> x;
 vector<double> freq;
 void read(const string& path){
  ifstream f(path); if(!f)throw runtime_error("Cannot open alignment: "+path);
  string l; while(getline(f,l)){
   if(!l.empty()&&l.back()=='\r')l.pop_back();
   if(l.empty())continue;
   if(l[0]=='>'){names.push_back(l.substr(1));seq.emplace_back();}
   else {if(seq.empty())throw runtime_error("FASTA header required"); for(unsigned char c:l)if(!isspace(c))seq.back()+=toupper(c);}
  }
  n=seq.size(); if(!n)throw runtime_error("Empty alignment"); L=seq[0].size();if(!L)throw runtime_error("Alignment has no columns");
  unordered_set<string> ids;
  long long dna=0, aa=0;bool dnaAlphabet=true;
  array<uint8_t,256>nucleotideCode{};
  for(unsigned char c:string("ACGTURYSWKMBDHVNX-?.*"))nucleotideCode[c]|=1;
  for(unsigned char c:string("ACGTU"))nucleotideCode[c]|=2;
  for(int i=0;i<n;i++){
   if(seq[i].size()!=size_t(L))throw runtime_error("Unequal aligned sequence lengths");
   if(names[i].empty()||!ids.insert(names[i]).second)throw runtime_error("Empty or duplicate sequence name");
   for(unsigned char c:seq[i]){if(!(nucleotideCode[c]&1))dnaAlphabet=false;if(c!='-'&&c!='?'&&c!='.'&&c!='N'&&c!='X') {aa++;if(nucleotideCode[c]&2)dna++;}}
  }
  S=(aa==0||double(dna)/aa>.94||dnaAlphabet)?4:20;
  string alphabet=S==4?"ACGT":"ARNDCQEGHILKMFPSTWYV";
  codeMask.fill((1u<<S)-1);for(int s=0;s<S;s++)codeMask[s]=1u<<s;
  string extra=S==4?"RYSWKMBDHV":"BZJ";numCodes=S+1+extra.size();
  if(S==4){int masks[]={5,10,6,9,12,3,14,13,11,7};for(int k=0;k<10;k++)codeMask[5+k]=masks[k];}
  else {codeMask[21]=(1u<<2)|(1u<<3);codeMask[22]=(1u<<5)|(1u<<6);codeMask[23]=(1u<<9)|(1u<<10);}
  array<uint8_t,256>decode;decode.fill(S);
  for(int k=0;k<S;k++)decode[(uint8_t)alphabet[k]]=k;
  for(int k=0;k<(int)extra.size();k++)decode[(uint8_t)extra[k]]=S+1+k;
  if(S==4)decode['U']=3;
  x.assign(n,vector<uint8_t>(L,S));freq.assign(S,.5);
  for(int i=0;i<n;i++)for(int j=0;j<L;j++){
   int k=decode[(uint8_t)seq[i][j]];x[i][j]=k;if(k<S)freq[k]++;
  }
  double z=accumulate(freq.begin(),freq.end(),0.);for(double&v:freq)v/=z;
  inputN=n;unordered_map<uint64_t,vector<int>>buckets;vector<int>representatives;
  for(int i=0;i<n;i++){
   uint64_t hash=1469598103934665603ULL;for(uint8_t c:x[i]){hash^=c;hash*=1099511628211ULL;}
   int found=-1;for(int k:buckets[hash])if(x[representatives[k]]==x[i]){found=k;break;}
   if(found<0){found=representatives.size();representatives.push_back(i);buckets[hash].push_back(found);aliases.emplace_back();}
   aliases[found].push_back(names[i]);
  }
  vector<string>newnames,newseq;vector<vector<uint8_t>>newx;
  for(int i:representatives){newnames.push_back(names[i]);newseq.push_back(move(seq[i]));newx.push_back(move(x[i]));}
  names=move(newnames);seq=move(newseq);x=move(newx);n=names.size();
  cerr<<"alignment "<<inputN<<" taxa ("<<n<<" distinct) x "<<L<<" sites; "<<(S==4?"DNA":"protein")<<"\n";
 }
};

// Published LG exchangeabilities, in ARNDCQEGHILKMFPSTWYV order.
static const double lg_lower[]={
 .425093,
 .276818,.751878,
 .395144,.123954,5.076149,
 2.489084,.534551,.528768,.062556,
 .969894,2.807908,1.695752,.523386,.084808,
 1.038545,.363970,.541712,5.243870,.003499,4.128591,
 2.066040,.390192,1.437645,.844926,.569265,.267959,.348847,
 .358858,2.426601,4.509238,.927114,.640543,4.813505,.423881,.311484,
 .149830,.126991,.191503,.010690,.320627,.072854,.044265,.008705,.108882,
 .395337,.301848,.068427,.015076,.594007,.582457,.069673,.044261,.366317,4.145067,
 .536518,6.326067,2.145078,.282959,.013266,3.234294,1.807177,.296636,.697264,.159069,.137500,
 1.124035,.484133,.371004,.025548,.893680,1.672569,.173735,.139538,.442472,4.273607,6.312358,.656604,
 .253701,.052722,.089525,.017416,1.105251,.035855,.018811,.089586,.682139,1.112727,2.592692,.023918,1.798853,
 1.177651,.332533,.161787,.394456,.075382,.624294,.419409,.196961,.508851,.078281,.249060,.390322,.099849,.094464,
 4.727182,.858151,4.008358,1.240275,2.784478,1.223828,.611973,1.739990,.990012,.064105,.182287,.748683,.346960,.361819,1.338132,
 2.139501,.578987,2.000679,.425860,1.143480,1.080136,.604545,.129836,.584262,1.033739,.302936,1.136863,2.020366,.165001,.571468,6.472279,
 .180717,.593607,.045376,.029890,.670128,.236199,.077852,.268491,.597054,.111660,.619632,.049906,.696175,2.457121,.095131,.248862,.140825,
 .218959,.314440,.612025,.135107,1.165532,.257336,.120037,.054679,5.306834,.232523,.299648,.131932,.481306,7.803902,.089613,.400547,.245841,3.151815,
 2.547870,.170887,.083688,.037967,1.959291,.210332,.245034,.076701,.119013,10.649107,1.702745,.185202,1.898718,.654683,.296501,.098369,2.188158,.189510,.249313};
static const double lg_freq[]={.079066,.055941,.041977,.053052,.012937,.040767,.071586,.057337,.022355,.062157,.099081,.064600,.022951,.042302,.044040,.061197,.053287,.012066,.034155,.069147};

// Regularized incomplete gamma and equal-probability conditional means.
double gammaP(double a,double x){
 if(x<=0)return 0.; double gl=lgamma(a);
 if(x<a+1){double term=1/a,sum=term;for(int k=1;k<500;k++){term*=x/(a+k);sum+=term;if(abs(term)<abs(sum)*1e-14)break;}return min(1.,sum*exp(-x+a*log(x)-gl));}
 double b=x+1-a,c=1e300,d=1/b,h=d;
 for(int k=1;k<500;k++){double an=-k*(k-a);b+=2;d=an*d+b;if(abs(d)<1e-300)d=1e-300;c=b+an/c;if(abs(c)<1e-300)c=1e-300;d=1/d;double del=d*c;h*=del;if(abs(del-1)<1e-14)break;}
 return max(0.,1-exp(-x+a*log(x)-gl)*h);
}
struct Model {
 int S,C=4; double alpha=.7;
 bool proteinF=true;
 int numCodes;array<uint32_t,32>codeMask;array<double,32>codeFreq{};
 vector<double> pi,ex,U,eig,rates,proj,projCode,sqrtRatio;
 Model(const Alignment&a):S(a.S),numCodes(a.numCodes),codeMask(a.codeMask),pi(a.freq),ex(S*S,1),U(S*S),eig(S){
  if(S==20){int k=0;for(int i=1;i<S;i++)for(int j=0;j<i;j++)ex[i*S+j]=ex[j*S+i]=lg_lower[k++];}
  else {ex[0*S+2]=ex[2*S+0]=3;ex[1*S+3]=ex[3*S+1]=3;}
  update();setalpha(alpha);
 }
 void setalpha(double a){
  alpha=a; rates.resize(C);double prev=0;
  for(int c=0;c<C;c++){
   double cum=1;
   if(c<C-1){double lo=0,hi=max(1.,a);while(gammaP(a,hi)<double(c+1)/C)hi*=2;for(int j=0;j<70;j++){double m=(lo+hi)/2;if(gammaP(a,m)<double(c+1)/C)lo=m;else hi=m;}cum=gammaP(a+1,(lo+hi)/2);}
   rates[c]=max(1e-6,C*(cum-prev));prev=cum;
  }
  double sum=accumulate(rates.begin(),rates.end(),0.);for(double&r:rates)r*=C/sum;
 }
 void update(){
  vector<double> B(S*S,0); double z=0;
  for(int i=0;i<S;i++){for(int j=0;j<S;j++)if(i!=j){B[i*S+j]=ex[i*S+j]*sqrt(pi[i]*pi[j]);B[i*S+i]-=ex[i*S+j]*pi[j];}z-=pi[i]*B[i*S+i];}
  for(double&v:B)v/=z;fill(U.begin(),U.end(),0);for(int i=0;i<S;i++)U[i*S+i]=1;
  for(int it=0;it<100*S*S;it++){
   int p=0,q=1;double mx=0;for(int i=0;i<S;i++)for(int j=i+1;j<S;j++)if(abs(B[i*S+j])>mx){mx=abs(B[i*S+j]);p=i;q=j;}
   if(mx<1e-14)break;
   double tau=(B[q*S+q]-B[p*S+p])/(2*B[p*S+q]);double t=copysign(1.,tau)/(abs(tau)+sqrt(1+tau*tau));double c=1/sqrt(1+t*t),s=t*c;
   double b=B[p*S+q];B[p*S+p]-=t*b;B[q*S+q]+=t*b;B[p*S+q]=B[q*S+p]=0;
   for(int k=0;k<S;k++)if(k!=p&&k!=q){double bp=B[k*S+p],bq=B[k*S+q];B[k*S+p]=B[p*S+k]=c*bp-s*bq;B[k*S+q]=B[q*S+k]=s*bp+c*bq;}
   for(int k=0;k<S;k++){double a=U[k*S+p],bq=U[k*S+q];U[k*S+p]=c*a-s*bq;U[k*S+q]=s*a+c*bq;}
  }
  for(int i=0;i<S;i++)eig[i]=min(0.,B[i*S+i]);
  proj.resize(S*S);for(int i=0;i<S;i++)for(int j=0;j<S;j++)proj[i*S+j]=sqrt(pi[j])*U[j*S+i];
  projCode.assign(S*32,0);codeFreq.fill(0);
  for(int code=0;code<numCodes;code++)for(int s=0;s<S;s++)if(codeMask[code]&(1u<<s)){codeFreq[code]+=pi[s];for(int e=0;e<S;e++)projCode[e*32+code]+=proj[e*S+s];}
  sqrtRatio.resize(S*S);for(int i=0;i<S;i++)for(int j=0;j<S;j++)sqrtRatio[i*S+j]=sqrt(pi[j]/pi[i]);
 }
 array<double,1600> matrix(double t)const{
  array<double,1600>P;double decay[80];for(int c=0;c<C;c++)for(int k=0;k<S;k++)decay[c*S+k]=exp(eig[k]*t*rates[c]);
  for(int c=0;c<C;c++)for(int i=0;i<S;i++)for(int j=i;j<S;j++){
   double v=0;for(int k=0;k<S;k++)v+=U[i*S+k]*U[j*S+k]*decay[c*S+k];
   P[(c*S+i)*S+j]=max(0.,v*sqrtRatio[i*S+j]);P[(c*S+j)*S+i]=max(0.,v*sqrtRatio[j*S+i]);
  }return P;
 }
};

struct Node{int p=-1,a=-1,b=-1;double t=.1;};
struct Tree {
 int n,root;vector<Node> v;
 Tree(int n):n(n),root(-1),v(2*n-1){}
 void link(int p,int a,int b,double ta,double tb){v[p].a=a;v[p].b=b;v[a].p=v[b].p=p;v[a].t=clamp(ta,MINBR,MAXBR);v[b].t=clamp(tb,MINBR,MAXBR);}
 string label(const string&s)const{string o="'";for(char c:s){o+=c;if(c=='\'')o+='\'';}return o+"'";}
 void group(ostream&o,const vector<string>&names,int lo,int hi,double len)const{
  if(hi-lo==1)o<<label(names[lo]);else {int mid=(lo+hi)/2;o<<'(';group(o,names,lo,mid,0);o<<',';group(o,names,mid,hi,0);o<<')';}o<<':'<<setprecision(9)<<len;
 }
 void emit(ostream&o,int u,const Alignment&a)const {if(u<n){group(o,a.aliases[u],0,a.aliases[u].size(),max(MINBR,v[u].t));return;}o<<'(';emit(o,v[u].a,a);o<<',';emit(o,v[u].b,a);o<<"):"<<setprecision(9)<<max(MINBR,v[u].t);}
 int depth()const{if(n<3)return 1;int ans=0;vector<pair<int,int>>todo={{root,1}};while(!todo.empty()){auto [u,d]=todo.back();todo.pop_back();ans=max(ans,d);if(u>=n){todo.emplace_back(v[u].a,d+1);todo.emplace_back(v[u].b,d+1);}}return ans;}
 void write(const string&path,const Alignment&a)const{
  ofstream o(path);if(!o)throw runtime_error("Cannot write tree: "+path);
  if(n==1){const auto&names=a.aliases[0];int k=names.size();if(k==1)group(o,names,0,1,0);else{o<<'(';int parts=min(3,k);for(int p=0;p<parts;p++){if(p)o<<',';group(o,names,p*k/parts,(p+1)*k/parts,0);}o<<')';}o<<";\n";return;}
  if(n==2){o<<'(';if(a.inputN==2){emit(o,0,a);o<<',';emit(o,1,a);}else {int k=a.aliases[0].size()>=2?0:1;int z=a.aliases[k].size();group(o,a.aliases[k],0,z/2,0);o<<',';group(o,a.aliases[k],z/2,z,0);o<<',';group(o,a.aliases[1-k],0,a.aliases[1-k].size(),v[0].t+v[1].t);}o<<");\n";return;}
  o<<'(';emit(o,v[root].a,a);o<<',';emit(o,v[root].b,a);o<<',';group(o,a.aliases[0],0,a.aliases[0].size(),v[root].t);o<<");\n";
 }
};

struct Distances {
 int n,W,bits;vector<uint64_t> planes;vector<uint8_t>sampled; vector<float>D,V;
 Distances(const Alignment&a,const Model&model,bool ml=true):n(a.n){
  double alpha=model.alpha;
  int len=min(a.L,a.S==4?12000:16000);bits=a.S==4?2:5;W=(len+63)/64;
  planes.assign(size_t(n)*(bits+1)*W,0);
  if(a.S==20&&ml)sampled.assign(size_t(n)*len,a.S);
  for(int i=0;i<n;i++)for(int p=0;p<len;p++){
   int s=a.x[i][size_t(p)*a.L/len];if(s>=a.S)continue;
   if(!sampled.empty())sampled[size_t(i)*len+p]=s;
   auto base=planes.data()+size_t(i)*(bits+1)*W;uint64_t bit=1ULL<<(p%64);base[p/64]|=bit;
   for(int k=0;k<bits;k++)if(s&(1<<k))base[(k+1)*W+p/64]|=bit;
  }
  D.assign(size_t(n)*n,0);V.assign(size_t(n)*n,0);
  double f=1;for(double p:a.freq)f-=p*p;
  const int NG=512,NP=a.S*(a.S+1)/2;vector<double>grid(NG),logs(NG*NP),matches(NG);int pairIndex[400],pair=0;
  for(int i=0;i<a.S;i++)for(int j=i;j<a.S;j++)pairIndex[i*a.S+j]=pairIndex[j*a.S+i]=pair++;
  for(int g=0;g<NG;g++){
   grid[g]=exp(log(1e-5)+(log(20.)-log(1e-5))*g/(NG-1));auto mat=model.matrix(grid[g]);double pm=0;int k=0;
   for(int i=0;i<a.S;i++)for(int j=i;j<a.S;j++){
    double z=0;for(int c=0;c<model.C;c++)z+=model.pi[i]*mat[(c*a.S+i)*a.S+j]/model.C;
    if(i==j)pm+=z;logs[g*NP+k++]=log(max(1e-300,z));
   }matches[g]=pm;
  }
  #pragma omp parallel for schedule(dynamic,8)
  for(int i=0;i<n;i++)for(int j=0;j<i;j++){
   auto a1=planes.data()+size_t(i)*(bits+1)*W;auto b1=planes.data()+size_t(j)*(bits+1)*W;
   int valid=0,diff=0,tv=0,cnt[210],used[210],nnz=0;fill(cnt,cnt+NP,0);
   if(bits==5&&ml){
    const uint8_t*aa=&sampled[size_t(i)*len],*bb=&sampled[size_t(j)*len];
    for(int p=0;p<len;p++)if(aa[p]<a.S&&bb[p]<a.S){valid++;int k=pairIndex[aa[p]*a.S+bb[p]];if(cnt[k]++==0)used[nnz++]=k;}
   }else for(int w=0;w<W;w++){
    uint64_t v=a1[w]&b1[w],x=0;valid+=__builtin_popcountll(v);
    if(bits==2&&ml){
     uint64_t al=a1[W+w],ah=a1[2*W+w],bl=b1[W+w],bh=b1[2*W+w];
     uint64_t as[4]={~al&~ah,al&~ah,~al&ah,al&ah},bs[4]={~bl&~bh,bl&~bh,~bl&bh,bl&bh};
     int k=0;for(int s=0;s<4;s++)for(int r=s;r<4;r++){uint64_t z=as[s]&bs[r];if(s!=r)z|=as[r]&bs[s];cnt[k++]+=__builtin_popcountll(z&v);}
    }else{
     for(int k=1;k<=bits;k++)x|=a1[k*W+w]^b1[k*W+w];diff+=__builtin_popcountll(x&v);if(bits==2)tv+=__builtin_popcountll((a1[W+w]^b1[W+w])&v);
    }
   }
   double d;
   if(valid<1)d=5;
   else if(ml){
    if(bits==2)for(int k=0;k<10;k++)if(cnt[k])used[nnz++]=k;
    auto score=[&](int g){double z=0;for(int k=0;k<nnz;k++)z+=cnt[used[k]]*logs[g*NP+used[k]];return z;};
    int lo=0,hi=NG-1;while(hi-lo>3){int x=lo+(hi-lo)/3,y=hi-(hi-lo)/3;if(score(x)<score(y))lo=x;else hi=y;}
    int best=lo;for(int k=lo+1;k<=hi;k++)if(score(k)>score(best))best=k;
    d=grid[best];if(best>0&&best<NG-1){double fm=score(best-1),f0=score(best),fp=score(best+1),den=fm+fp-2*f0;if(den<0){double shift=clamp(.5*(fm-fp)/den,-.5,.5);d*=exp(shift*(log(20.)-log(1e-5))/(NG-1));}}
   }
   else if(bits==2){double q=double(tv)/valid,p=double(diff-tv)/valid;double x=max(.03,1-2*p-q),y=max(.03,1-2*q);d=alpha*.5*(pow(x,-1/alpha)-1)+alpha*.25*(pow(y,-1/alpha)-1);}
   else {double match=1-double(diff)/valid;int lo=0,hi=NG-1;while(hi-lo>1){int mid=(lo+hi)/2;if(matches[mid]>match)lo=mid;else hi=mid;}double frac=clamp((matches[lo]-match)/max(1e-15,matches[lo]-matches[hi]),0.,1.);d=grid[lo]*(1-frac)+grid[hi]*frac;}
   d=min(20.,max(1e-6,d));D[size_t(i)*n+j]=D[size_t(j)*n+i]=d;
   V[size_t(i)*n+j]=V[size_t(j)*n+i]=d*len/max(8,valid);
  }
 }
 float&d(int i,int j){return D[size_t(i)*n+j];}
 Tree nj(bool bionj=true,bool gapweight=true){
  Tree t(n);if(n==1){t.root=0;return t;}if(n==2){t.v[0].t=t.v[1].t=d(0,1)/2;t.root=2;t.link(2,0,1,d(0,1)/2,d(0,1)/2);return t;}
  vector<int>active(n),ids(n),near(n,-1);iota(active.begin(),active.end(),0);iota(ids.begin(),ids.end(),0);
  vector<double>sum(n),bound(n,-1e100),vs(n);vector<char>live(n,1);vector<float>var;
  if(bionj){if(gapweight)var=move(V);else{V.clear();V.shrink_to_fit();var=D;}for(int i=0;i<n;i++)for(int j=0;j<n;j++)vs[i]+=var[size_t(i)*n+j];}else {V.clear();V.shrink_to_fit();}
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)sum[i]+=d(i,j);
  int next=n;
  while(active.size()>2){
   int m=active.size(),bi=-1,bj=-1;double best=1e100;
   if(m==n||m<100||n<400){
    #pragma omp parallel for if(m>256) schedule(static)
    for(int row=0;row<m;row++){int i=active[row];double b=1e100;int jbest=-1;for(int j:active)if(j!=i){double q=d(i,j)-(sum[i]+sum[j])/(m-2);if(q<b){b=q;jbest=j;}}near[i]=jbest;bound[i]=b;}
    for(int i:active)if(bound[i]<best){best=bound[i];bi=i;bj=near[i];}
   }else{
    // Refresh a changing shortlist of row minima, then search the best rows.
    for(int i:active){int j=near[i];if(j>=0&&live[j]){double q=d(i,j)-(sum[i]+sum[j])/(m-2);if(q<best){best=q;bi=i;bj=j;}}}
    int scans=min(m,max(24,int(sqrt(m)*2)));
    vector<pair<double,int>>rank;rank.reserve(m);
    for(int i:active){int j=near[i];double q=j>=0&&live[j]?d(i,j)-(sum[i]+sum[j])/(m-2):-1e90;rank.emplace_back(q,i);}
    if(scans<m)nth_element(rank.begin(),rank.begin()+scans,rank.end());
    #pragma omp parallel for if(m>512) schedule(static)
    for(int k=0;k<scans;k++){int i=rank[k].second;double b=1e100;int jb=-1;for(int j:active)if(i!=j){double q=d(i,j)-(sum[i]+sum[j])/(m-2);if(q<b){b=q;jb=j;}}near[i]=jb;bound[i]=b;}
    for(int k=0;k<scans;k++){int i=rank[k].second;if(bound[i]<best){best=bound[i];bi=i;bj=near[i];}}
   }
   int i=bi,j=bj;double dij=d(i,j),ti=.5*(dij+(sum[i]-sum[j])/(m-2)),tj=dij-ti;
   t.link(next,ids[i],ids[j],max(MINBR,ti),max(MINBR,tj));ids[i]=next++;
   double si=0,svi=0,lam=.5,vij=bionj?var[size_t(i)*n+j]:0;
   if(bionj&&vij>1e-12)lam=clamp(.5+(vs[j]-vs[i])/(2*(m-2)*vij),0.,1.);
   for(int k:active)if(k!=i&&k!=j){double dik=d(i,k),djk=d(j,k),v=max(1e-6,lam*(dik-ti)+(1-lam)*(djk-tj));sum[k]+=v-dik-djk;d(i,k)=d(k,i)=v;si+=v;
    if(bionj){double vi=var[size_t(i)*n+k],vj=var[size_t(j)*n+k],nv=max(1e-8,lam*vi+(1-lam)*vj-lam*(1-lam)*vij);vs[k]+=nv-vi-vj;var[size_t(i)*n+k]=var[size_t(k)*n+i]=nv;svi+=nv;}
   }
   sum[i]=si;vs[i]=svi;live[j]=0;active.erase(find(active.begin(),active.end(),j));near[i]=-1;
  }
  // Convert the last joining edge into a tree rooted next to taxon zero.
  vector<vector<pair<int,double>>>adj(2*n-2);
  for(int u=0;u<next;u++)if(t.v[u].p>=0){int p=t.v[u].p;adj[u].emplace_back(p,t.v[u].t);adj[p].emplace_back(u,t.v[u].t);}
  int u=ids[active[0]],v=ids[active[1]];double len=d(active[0],active[1]);adj[u].emplace_back(v,len);adj[v].emplace_back(u,len);
  t.v.assign(2*n-2,Node{});t.root=adj[0][0].first;
  function<void(int,int,double)>orient=[&](int u,int p,double len){t.v[u].p=p;t.v[u].t=clamp(len,MINBR,MAXBR);int k=0;for(auto e:adj[u])if(e.first!=p){if(k++==0)t.v[u].a=e.first;else t.v[u].b=e.first;orient(e.first,u,e.second);}};
  orient(t.root,0,adj[0][0].second);t.v[0].p=-1;
  return t;
 }
};

struct Msg {
 vector<float,CacheAllocator<float>> x;vector<double,CacheAllocator<double>> sc;
 int rawTip=-1;
 void init(int S,int C,int P){x.resize(size_t(S)*C*P);sc.resize(size_t(C)*P);}
};
struct Engine {
 Alignment&a;Tree&t;Model&m;int S,C,P,L;vector<int>sites,wt;vector<vector<uint8_t>>tip;
 vector<Msg>down;vector<Msg>ups;vector<char>visited,nniDone;vector<int>pending;array<int,32>singletonCounts{};int moves=0;double totalWeight=0,constant=0;bool thorough=false;
 Engine(Alignment&a,Tree&t,Model&m,int cap=0,int offset=-1,bool verbose=true):a(a),t(t),m(m),S(m.S),C(m.C){
  int len=cap?min(cap,a.L-max(0,offset)):a.L;
  unordered_map<string,int>patterns;
  for(int z=0;z<len;z++){
   int pos=offset<0?size_t(z)*a.L/len:offset+z;string key;key.resize(a.n);int observed=0,last=0;
   for(int j=0;j<a.n;j++){key[j]=a.x[j][pos];if(a.x[j][pos]!=S){observed++;last=a.x[j][pos];}}
   if(observed<2){if(observed==1)singletonCounts[last]++;continue;}
   auto it=patterns.find(key);if(it==patterns.end()){int k=sites.size();patterns.emplace(move(key),k);sites.push_back(pos);wt.push_back(1);}else wt[it->second]++;
  }
  L=sites.size();P=(L+7)/8*8;totalWeight=len;
  refreshConstant();
  tip.assign(a.n,vector<uint8_t>(P,S));for(int i=0;i<a.n;i++)for(int j=0;j<L;j++)tip[i][j]=a.x[i][sites[j]];
  wt.resize(P,0);down.resize(t.v.size());for(int i=a.n;i<(int)t.v.size();i++)down[i].init(S,C,P);
  if(verbose)cerr<<"likelihood: "<<L<<" patterns, "<<len<<" columns, "<<C<<" rate categories; cache "<<setprecision(3)<<double(t.v.size()-a.n)*P*C*(S*4+8)/1e9<<" GB\n";
 }
 void refreshConstant(){constant=0;for(int k=0;k<m.numCodes;k++)if(singletonCounts[k])constant+=singletonCounts[k]*log(m.codeFreq[k]);}
 void init(Msg&v){v.init(S,C,P);}
 void leaf(int u,double len,Msg&o){
  init(o);o.rawTip=len==0?u:-1;if(!P)return;array<double,1600>pr;if(len!=0)pr=m.matrix(len);fill(o.sc.begin(),o.sc.end(),0);
  #pragma omp parallel for if(P>parThreshold) schedule(static)
  for(int c=0;c<C;c++)for(int i=0;i<S;i++){float tab[32];
   if(len==0){for(int code=0;code<m.numCodes;code++)tab[code]=(m.codeMask[code]>>i)&1u;}
   else {for(int j=0;j<S;j++)tab[j]=pr[(c*S+i)*S+j];tab[S]=1;
    for(int code=S+1;code<m.numCodes;code++){double sum=0;uint32_t mask=m.codeMask[code];while(mask){int s=__builtin_ctz(mask);mask&=mask-1;sum+=pr[(c*S+i)*S+s];}tab[code]=sum;}
   }
   float*dest=&o.x[(c*S+i)*P];
   #pragma omp simd
   for(int k=0;k<P;k++)dest[k]=tab[tip[u][k]];
  }
 }
 void product(const Msg&a,const Msg&b,Msg&o){
  init(o);o.rawTip=-1;
  #pragma omp parallel for if(P>parThreshold) schedule(static)
  for(int cb=0;cb<C*((P+63)/64);cb++){
   int c=cb/((P+63)/64),start=(cb%((P+63)/64))*64,len=min(64,P-start);float mx[64]={},inv[64];
   for(int s=0;s<S;s++){const float*aa=&a.x[(c*S+s)*P+start],*bb=&b.x[(c*S+s)*P+start];float*oo=&o.x[(c*S+s)*P+start];
    #pragma omp simd
    for(int k=0;k<len;k++){float z=aa[k]*bb[k];oo[k]=z;mx[k]=max(mx[k],z);}
   }
   for(int k=0;k<len;k++){double z=max(1e-30f,mx[k]);o.sc[c*P+start+k]=a.sc[c*P+start+k]+b.sc[c*P+start+k]+log(z);inv[k]=1/z;}
   for(int s=0;s<S;s++){float*oo=&o.x[(c*S+s)*P+start];
    #pragma omp simd
    for(int k=0;k<len;k++)oo[k]*=inv[k];
   }
  }
 }
 void transform(const Msg&a,double len,Msg&o){
  if(a.rawTip>=0){leaf(a.rawTip,len,o);return;}
  init(o);o.rawTip=-1;auto pr=m.matrix(len);
  #pragma omp parallel for if(P>parThreshold) schedule(static)
  for(int cb=0;cb<C*((P+63)/64);cb++){
   int c=cb/((P+63)/64),start=(cb%((P+63)/64))*64,end=min(P,start+64);
   bool flat[64];int nflat=0;
   for(int k=start;k<end;k++){bool same=true;for(int i=0;i<S;i++)if(a.x[(c*S+i)*P+k]!=1.f){same=false;break;}flat[k-start]=same;nflat+=same;}
   if(nflat==end-start){for(int i=0;i<S;i++)fill(o.x.begin()+(c*S+i)*P+start,o.x.begin()+(c*S+i)*P+end,1.f);for(int k=start;k<end;k++)o.sc[c*P+k]=a.sc[c*P+k];continue;}
   for(int i=0;i<S;i++){
    float*dest=&o.x[(c*S+i)*P];fill(dest+start,dest+end,0.f);
    for(int j=0;j<S;j++){float p=pr[(c*S+i)*S+j];const float*src=&a.x[(c*S+j)*P];
     #pragma omp simd
     for(int k=start;k<end;k++)dest[k]+=p*src[k];
    }
   }
   for(int k=start;k<end;k++){if(flat[k-start]){o.sc[c*P+k]=a.sc[c*P+k];for(int i=0;i<S;i++)o.x[(c*S+i)*P+k]=1.f;continue;}float mx=0;for(int i=0;i<S;i++)mx=max(mx,o.x[(c*S+i)*P+k]);double z=max(1e-30f,mx);o.sc[c*P+k]=a.sc[c*P+k]+log(z);float inv=1/z;for(int i=0;i<S;i++)o.x[(c*S+i)*P+k]*=inv;}
  }
 }
 const Msg&get(int u,Msg&scratch){if(u<a.n){leaf(u,t.v[u].t,scratch);return scratch;}return down[u];}
 void raw(int u,Msg&o){if(u<a.n){leaf(u,0.,o);return;}Msg aa,bb;const Msg&A=get(t.v[u].a,aa);const Msg&B=get(t.v[u].b,bb);product(A,B,o);}
 void calcdown(int u){checkBudget();if(u<a.n)return;calcdown(t.v[u].a);calcdown(t.v[u].b);Msg z;raw(u,z);transform(z,t.v[u].t,down[u]);}
 double likelihood(){refreshConstant();if(!L)return constant;calcdown(t.root);Msg z;leaf(0,0,z);return join(down[t.root],z);}
 double join(const Msg&A,const Msg&B){
  double ans=constant;
  #pragma omp parallel for reduction(+:ans) if(P>parThreshold) schedule(static)
  for(int k=0;k<L;k++){double ll[4],mx=-1e300;for(int c=0;c<C;c++){double z=0;for(int s=0;s<S;s++)z+=m.pi[s]*A.x[(c*S+s)*P+k]*B.x[(c*S+s)*P+k];ll[c]=log(max(1e-300,z))+A.sc[c*P+k]+B.sc[c*P+k];mx=max(mx,ll[c]);}double z=0;for(int c=0;c<C;c++)z+=exp(ll[c]-mx);ans+=wt[k]*(mx+log(z/C));}
  return ans;
 }
 struct Coeff{vector<double,CacheAllocator<double>>x,base;};
 void coefficients(const Msg&A,const Msg&B,Coeff&o){
  o.x.resize(size_t(C)*S*P);o.base.resize(P);
  #pragma omp parallel for if(P>parThreshold) schedule(static)
  for(int block=0;block<(P+63)/64;block++){
   int start=block*64,len=min(64,P-start);double scale[256];
   for(int k=0;k<len;k++){double mx=-1e300;for(int c=0;c<C;c++)mx=max(mx,A.sc[c*P+start+k]+B.sc[c*P+start+k]);o.base[start+k]=mx;for(int c=0;c<C;c++)scale[c*64+k]=exp(A.sc[c*P+start+k]+B.sc[c*P+start+k]-mx);}
   for(int c=0;c<C;c++)for(int e=0;e<S;e++){
    double x[64]={},y[64]={};
    if(A.rawTip<0&&B.rawTip<0){
     for(int s=0;s<S;s++){double u=m.proj[e*S+s];const float*aa=&A.x[(c*S+s)*P+start],*bb=&B.x[(c*S+s)*P+start];
      #pragma omp simd
      for(int k=0;k<len;k++){x[k]+=u*aa[k];y[k]+=u*bb[k];}
     }
    }else{
     if(A.rawTip>=0){for(int k=0;k<len;k++)x[k]=m.projCode[e*32+tip[A.rawTip][start+k]];}
     else for(int s=0;s<S;s++){double u=m.proj[e*S+s];const float*aa=&A.x[(c*S+s)*P+start];
      #pragma omp simd
      for(int k=0;k<len;k++)x[k]+=u*aa[k];
     }
     if(B.rawTip>=0){for(int k=0;k<len;k++)y[k]=m.projCode[e*32+tip[B.rawTip][start+k]];}
     else for(int s=0;s<S;s++){double u=m.proj[e*S+s];const float*bb=&B.x[(c*S+s)*P+start];
      #pragma omp simd
      for(int k=0;k<len;k++)y[k]+=u*bb[k];
     }
    }
    double*dest=&o.x[(c*S+e)*P+start];const double*sc=&scale[c*64];
    #pragma omp simd
    for(int k=0;k<len;k++)dest[k]=x[k]*y[k]*sc[k];
   }
  }
 }
 array<double,3>eval(const Coeff&o,double len){
  double e[80],d[80],h[80];for(int c=0;c<C;c++)for(int s=0;s<S;s++){int i=c*S+s;double x=m.eig[s]*m.rates[c];e[i]=exp(len*x);d[i]=e[i]*x;h[i]=d[i]*x;}
  double ll=constant,dl=0,dd=0;
  #pragma omp parallel for reduction(+:ll,dl,dd) if(P>parThreshold) schedule(static)
  for(int block=0;block<(L+63)/64;block++){
   int start=block*64,len=min(64,L-start);double f[64]={},g[64]={},j[64]={};
   for(int i=0;i<C*S;i++){const double*x=&o.x[i*P+start];double ee=e[i],de=d[i],he=h[i];
    #pragma omp simd
    for(int k=0;k<len;k++){f[k]+=x[k]*ee;g[k]+=x[k]*de;j[k]+=x[k]*he;}
   }
   for(int k=0;k<len;k++){f[k]=max(f[k],1e-300);double d1=g[k]/f[k];ll+=wt[start+k]*(log(f[k]/C)+o.base[start+k]);dl+=wt[start+k]*d1;dd+=wt[start+k]*(j[k]/f[k]-d1*d1);}
  }return {ll,dl,dd};
 }
 pair<double,double>opt(const Coeff&o,double len,int steps=8){
  len=clamp(len,MINBR,MAXBR);auto f=eval(o,len);double best=f[0],bt=len,lo=MINBR,hi=MAXBR;
  for(int it=0;it<steps;it++){
   if(f[1]>0)lo=len;else hi=len;
   double next=(f[2]<0)?len-f[1]/f[2]: (f[1]>0?len*2:len*.5);
   if(!(next>lo&&next<hi))next=(f[1]>0)?min((len+hi)*.5,len*2+.001):max((len+lo)*.5,len*.25);
   next=clamp(next,MINBR,MAXBR);if(abs(next-len)<1e-6*(1+len))break;
   auto g=eval(o,next);
   if(g[0]<f[0]&&f[2]<0){next=(next+len)/2;g=eval(o,next);}
   if(g[0]>best){best=g[0];bt=next;}
   if(abs(g[0]-f[0])<1e-5&&abs(next-len)<.005)break;
   len=next;f=g;
  }return {bt,best};
 }
 pair<double,double>optpair(const Msg&A,const Msg&B,double len){Coeff q;coefficients(A,B,q);return opt(q,len);}
 struct QuartetFit{array<double,5>len;double ll;int split;};
 QuartetFit fitquartet(const array<const Msg*,4>&ext,array<double,5>lens,int split,int cycles){
  array<int,4>order={0,1,2,3};if(split==1)swap(order[1],order[2]);if(split==2)swap(order[1],order[3]);
  array<Msg,4>legs;for(int i=0;i<4;i++)transform(*ext[i],lens[i],legs[i]);
  Msg left,right,across,outside;double ll=-1e300;
  for(int cycle=0;cycle<cycles;cycle++){
   product(legs[order[0]],legs[order[1]],left);product(legs[order[2]],legs[order[3]],right);
   auto fit=optpair(left,right,lens[4]);lens[4]=fit.first;ll=fit.second;
   for(int k=0;k<4;k++){
    int i=order[k],j=order[k^1],r=order[k<2?2:0],s=order[k<2?3:1];
    product(legs[r],legs[s],right);transform(right,lens[4],across);product(across,legs[j],outside);
    auto f=optpair(*ext[i],outside,lens[i]);lens[i]=f.first;ll=f.second;transform(*ext[i],lens[i],legs[i]);
   }
  }
  product(legs[order[0]],legs[order[1]],left);product(legs[order[2]],legs[order[3]],right);
  auto f=optpair(left,right,lens[4]);lens[4]=f.first;ll=f.second;
  return {lens,ll,split};
 }
 void dfs(int u,const Msg&above,bool search,int depth){
  checkBudget();if(!timeAvailable())return;bool first=!visited[u];visited[u]=1;
  // above is the conditional vector on the parent's side, before this edge.
  Msg rawu;pair<double,double>fit;
  if(first){raw(u,rawu);fit=optpair(above,rawu,t.v[u].t);t.v[u].t=fit.first;}
  if(u<a.n){pending[u]=0;return;}
  Msg up;transform(above,t.v[u].t,up);
  while(timeAvailable()){
   int x=t.v[u].a;if(!pending[x])x=t.v[u].b;if(!pending[x])break;
   int sib=t.v[u].a==x?t.v[u].b:t.v[u].a;Msg ss,ctx;product(up,get(sib,ss),ctx);dfs(x,ctx,search,depth+1);
   if(search&&x>=a.n&&!nniDone[x]&&timeAvailable()){
    nniDone[x]=1;
    sib=t.v[u].a==x?t.v[u].b:t.v[u].a;
    int c=t.v[x].a,d=t.v[x].b;Msg bs,cs,ds;
    const Msg&B=get(sib,bs);const Msg&Cc=get(c,cs);const Msg&D=get(d,ds);
    Msg A0,A1;product(up,B,A0);product(Cc,D,A1);auto orig=optpair(A0,A1,t.v[x].t);double best=orig.second,bl=orig.first;int which=0;
    product(up,Cc,A0);product(B,D,A1);auto alt1=optpair(A0,A1,max(.01,t.v[x].t));if(alt1.second>best+1e-4){best=alt1.second;bl=alt1.first;which=1;}
    product(up,D,A0);product(Cc,B,A1);auto alt2=optpair(A0,A1,max(.01,t.v[x].t));if(alt2.second>best+1e-4){best=alt2.second;bl=alt2.first;which=2;}
    if(thorough){
     Msg rb,rc,rd;raw(sib,rb);raw(c,rc);raw(d,rd);
     array<const Msg*,4>ext={&above,&rb,&rc,&rd};array<double,5>lens={t.v[u].t,t.v[sib].t,t.v[c].t,t.v[d].t,orig.first};
     QuartetFit winner=fitquartet(ext,lens,0,1);
     if(alt1.second>orig.second-8||which==1){auto alt=fitquartet(ext,lens,1,1);if(alt.ll>winner.ll+1e-4)winner=alt;}
     if(alt2.second>orig.second-8||which==2){auto alt=fitquartet(ext,lens,2,1);if(alt.ll>winner.ll+1e-4)winner=alt;}
     if(winner.split)winner=fitquartet(ext,winner.len,winner.split,1);
     which=winner.split;bl=winner.len[4];t.v[u].t=winner.len[0];t.v[sib].t=winner.len[1];t.v[c].t=winner.len[2];t.v[d].t=winner.len[3];
     if(sib>=a.n)transform(rb,t.v[sib].t,down[sib]);if(c>=a.n)transform(rc,t.v[c].t,down[c]);if(d>=a.n)transform(rd,t.v[d].t,down[d]);
     transform(above,t.v[u].t,up);
    }
    t.v[x].t=bl;
    if(which){int swap=which==1?c:d;if(t.v[u].a==sib)t.v[u].a=swap;else t.v[u].b=swap;if(t.v[x].a==swap)t.v[x].a=sib;else t.v[x].b=sib;t.v[swap].p=u;t.v[sib].p=x;moves++;}
    raw(x,rawu);transform(rawu,t.v[x].t,down[x]);
    pending[x]=pending[t.v[x].a]+pending[t.v[x].b];
   }
  }
  pending[u]=pending[t.v[u].a]+pending[t.v[u].b];
  raw(u,rawu);if(first){fit=optpair(above,rawu,t.v[u].t);t.v[u].t=fit.first;}transform(rawu,t.v[u].t,down[u]);
 }
 double sweep(bool search,bool full=false){
  if(!L){moves=0;return constant;}
  moves=0;thorough=full;visited.assign(t.v.size(),0);nniDone.assign(t.v.size(),0);pending.assign(t.v.size(),0);
  function<int(int)>count=[&](int u){return pending[u]=u<a.n?1:1+count(t.v[u].a)+count(t.v[u].b);};count(t.root);
  Msg zero;leaf(0,0,zero);dfs(t.root,zero,search,0);double ll=join(down[t.root],zero);return ll;
 }
 // A small exact likelihood tree whose tips are conditional vectors for
 // disjoint, unchanged parts of the full tree. It is used to score SPR paths.
 struct Local {
  Engine&e;int K,root;vector<Node>v;vector<const Msg*>ext;vector<Msg>down;
  Local(Engine&e,int K):e(e),K(K),root(K),v(2*K-2),ext(K),down(2*K-2){}
  void raw(int u,Msg&o){if(u<K){o=*ext[u];return;}e.product(down[v[u].a],down[v[u].b],o);}
  void calc(int u){if(u>=K){calc(v[u].a);calc(v[u].b);}Msg r;raw(u,r);e.transform(r,v[u].t,down[u]);}
  double likelihood(){calc(root);return e.join(down[root],*ext[0]);}
  void dfs(int u,const Msg&above){
   Msg r;raw(u,r);auto f=e.optpair(above,r,v[u].t);v[u].t=f.first;
   if(u>=K){Msg up,ctx;e.transform(above,v[u].t,up);e.product(up,down[v[u].b],ctx);dfs(v[u].a,ctx);e.product(up,down[v[u].a],ctx);dfs(v[u].b,ctx);raw(u,r);f=e.optpair(above,r,v[u].t);v[u].t=f.first;}
   e.transform(r,v[u].t,down[u]);
  }
  double sweep(){dfs(root,*ext[0]);return e.join(down[root],*ext[0]);}
  void spr(int x,int dest){
   int p=v[x].p,g=v[p].p,s=v[p].a==x?v[p].b:v[p].a;
   if(g==0)root=s;else {if(v[g].a==p)v[g].a=s;else v[g].b=s;}v[s].p=g;v[s].t=clamp(v[s].t+v[p].t,MINBR,MAXBR);
   int z=v[dest].p;if(z==0)root=p;else {if(v[z].a==dest)v[z].a=p;else v[z].b=p;}
   double len=v[dest].t;v[p].p=z;v[p].t=max(MINBR,len/2);v[p].a=x;v[p].b=dest;v[x].p=v[dest].p=p;v[dest].t=max(MINBR,len/2);
  }
 };
 struct SprBest {double ll=-1e300;int K=0,root=-1;vector<Node>v;vector<int>map;};
 struct SprTrial {double ll;int x,y,direction;vector<int>left,right;};
 void sprpair(int u,int x,const vector<int>&left,int y,const vector<int>&right,const Msg&above,SprBest&best,vector<SprTrial>*shortlist=nullptr,int onlyDirection=-1){
  if(!timeAvailable())return;
  int hl=left.size(),hr=right.size(),K=hl+hr+3;
  vector<int>map(K*2-2);map[0]=t.v[u].p;map[1]=x;map[2]=y;map[K]=u;
  for(int j=0;j<hl;j++){int next=j==hl-1?x:left[j+1];map[3+j]=t.v[left[j]].a==next?t.v[left[j]].b:t.v[left[j]].a;map[K+1+j]=left[j];}
  for(int j=0;j<hr;j++){int next=j==hr-1?y:right[j+1];map[3+hl+j]=t.v[right[j]].a==next?t.v[right[j]].b:t.v[right[j]].a;map[K+1+hl+j]=right[j];}
  vector<Msg>raws(K);vector<const Msg*>ext(K);ext[0]=&above;for(int k=1;k<K;k++){raw(map[k],raws[k]);ext[k]=&raws[k];}
  Local original(*this,K);original.ext=ext;
  for(int k=1;k<(int)map.size();k++)original.v[k].t=t.v[map[k]].t;
  auto link=[&](int p,int a,int b){original.v[p].a=a;original.v[p].b=b;original.v[a].p=original.v[b].p=p;};
  link(K,hl?K+1:1,hr?K+1+hl:2);original.v[K].p=0;
  for(int j=0;j<hl;j++)link(K+1+j,3+j,j==hl-1?1:K+2+j);
  for(int j=0;j<hr;j++)link(K+1+hl+j,3+hl+j,j==hr-1?2:K+2+hl+j);
  for(int direction=0;direction<2;direction++){
   if(onlyDirection>=0&&direction!=onlyDirection)continue;
   Local candidate(*this,K);candidate.ext=ext;candidate.v=original.v;
   candidate.spr(direction==0?1:2,direction==0?2:1);
   double ll=candidate.likelihood();
   if(ll<best.ll-12.)continue;
   if(shortlist){shortlist->push_back({ll,x,y,direction,left,right});continue;}
   ll=candidate.sweep();
   if(ll<best.ll-2.)continue;
   ll=candidate.sweep();
   if(ll>best.ll+.002){best.ll=ll;best.K=K;best.root=candidate.root;best.v=move(candidate.v);best.map=map;}
  }
 }
 void searchspr(int u,const Msg&above,int radius){
  SprBest best;best.ll=join(down[u],above);
  struct Arm {int target;vector<int>path;};array<vector<Arm>,2>arms;
  for(int side=0;side<2;side++){vector<int>path;function<void(int)>walk=[&](int v){arms[side].push_back({v,path});if(v<a.n||(int)path.size()>=radius)return;path.push_back(v);walk(t.v[v].a);walk(t.v[v].b);path.pop_back();};walk(side==0?t.v[u].a:t.v[u].b);}
  vector<SprTrial>shortlist;
  for(const auto&left:arms[0])for(const auto&right:arms[1]){int distance=left.path.size()+right.path.size();if(distance>=2&&distance<=radius)sprpair(u,left.target,left.path,right.target,right.path,above,best,&shortlist);}
  sort(shortlist.begin(),shortlist.end(),[](const SprTrial&a,const SprTrial&b){return a.ll>b.ll;});
  int count=min(int(shortlist.size()),a.n<=200?16:S==4?10:8);
  for(int k=0;k<count;k++){const auto&q=shortlist[k];sprpair(u,q.x,q.left,q.y,q.right,above,best,nullptr,q.direction);}
  if(!best.K)return;
  int K=best.K;swap(best.map[K],best.map[best.root]);
  for(int k=1;k<(int)best.v.size();k++){
   int g=best.map[k];auto v=best.v[k];t.v[g].p=v.p==0?best.map[0]:best.map[v.p];t.v[g].t=v.t;
   if(k>=K){t.v[g].a=best.map[v.a];t.v[g].b=best.map[v.b];}
  }
  for(int k=1;k<K;k++)if(best.map[k]>=a.n){Msg r;raw(best.map[k],r);transform(r,t.v[best.map[k]].t,down[best.map[k]]);}
  function<void(int)>calc=[&](int k){if(k<K)return;calc(best.v[k].a);calc(best.v[k].b);int g=best.map[k];Msg r;raw(g,r);transform(r,t.v[g].t,down[g]);};calc(best.root);moves++;
 }
 void sprdfs(int u,const Msg&above,int radius){
  if(u<a.n||!timeAvailable())return;
  Msg up,ss,ctx;transform(above,t.v[u].t,up);
  int x=t.v[u].a;product(up,get(t.v[u].b,ss),ctx);sprdfs(x,ctx,radius);
  x=t.v[u].b;product(up,get(t.v[u].a,ss),ctx);sprdfs(x,ctx,radius);
  Msg r;raw(u,r);transform(r,t.v[u].t,down[u]);searchspr(u,above,radius);
 }
 double sprsweep(int radius){moves=0;if(!L)return constant;Msg zero;leaf(0,0,zero);sprdfs(t.root,zero,radius);return join(down[t.root],zero);}
 static constexpr int NGRID=12;
 struct NniScore {int p,x;array<double,NGRID>times;array<array<double,NGRID>,2>scores{};};
 void scoreNNI(int u,int x,const Msg&up,NniScore&score){
  int sib=t.v[u].a==x?t.v[u].b:t.v[u].a,c=t.v[x].a,d=t.v[x].b;Msg sb,sc,sd,left,right;
  const Msg&B=get(sib,sb);const Msg&Cc=get(c,sc);const Msg&D=get(d,sd);
  for(int which=0;which<2;which++){
   product(up,which==0?Cc:D,left);product(B,which==0?D:Cc,right);Coeff cf;coefficients(left,right,cf);
   for(int k=0;k<NGRID;k++)score.scores[which][k]+=eval(cf,score.times[k])[0];
  }
 }
 void collectdfs(int u,const Msg&above,vector<NniScore>&out){
  if(u<a.n)return;Msg up;transform(above,t.v[u].t,up);
  for(int x:{t.v[u].a,t.v[u].b}){
   int sib=t.v[u].a==x?t.v[u].b:t.v[u].a;Msg sb,ctx;const Msg&B=get(sib,sb);product(up,B,ctx);
   if(x>=a.n){
    int c=t.v[x].a,d=t.v[x].b;Msg sc,sd,left,right;const Msg&Cc=get(c,sc);const Msg&D=get(d,sd);
    product(Cc,D,right);Coeff cf;coefficients(ctx,right,cf);double base=eval(cf,t.v[x].t)[0];
    product(up,Cc,left);product(B,D,right);auto alt1=optpair(left,right,max(.01,t.v[x].t));
    product(up,D,left);product(B,Cc,right);auto alt2=optpair(left,right,max(.01,t.v[x].t));
    if(max(alt1.second,alt2.second)>base-18){NniScore score;score.p=u;score.x=x;score.times={MINBR,.001,.003,.008,.02,.05,.12,.3,.7,1.5,alt1.first,alt2.first};out.push_back(score);}
   }
   collectdfs(x,ctx,out);
  }
 }
 vector<NniScore>candidates(){
  vector<NniScore>out;
  if(!L){for(int x=a.n;x<(int)t.v.size();x++)if(t.v[x].p>=a.n){NniScore s;s.p=t.v[x].p;s.x=x;s.times={MINBR,.001,.003,.008,.02,.05,.12,.3,.7,1.5,t.v[x].t,.02};out.push_back(s);}return out;}
  Msg zero;leaf(0,0,zero);collectdfs(t.root,zero,out);return out;
 }
 void gatherdfs(int u,const Msg&above,vector<double>*g,vector<double>*h,vector<NniScore>*nn,const vector<int>&idx){
  checkBudget();
  if(g){Msg r;raw(u,r);Coeff cf;coefficients(above,r,cf);auto f=eval(cf,t.v[u].t);(*g)[u]+=f[1];(*h)[u]+=f[2];}
  if(u<a.n)return;
  Msg up,ss,ctx;transform(above,t.v[u].t,up);
  for(int x:{t.v[u].a,t.v[u].b}){
   if(nn&&idx[x]>=0)scoreNNI(u,x,up,(*nn)[idx[x]]);
   int sib=t.v[u].a==x?t.v[u].b:t.v[u].a;product(up,get(sib,ss),ctx);gatherdfs(x,ctx,g,h,nn,idx);
  }
 }
 double gather(vector<double>*g,vector<double>*h,vector<NniScore>*nn){
  if(!L){if(nn)for(auto&n:*nn)for(auto&row:n.scores)for(double&v:row)v+=constant;return constant;}
  calcdown(t.root);Msg zero;leaf(0,0,zero);double ll=join(down[t.root],zero);vector<int>idx(t.v.size(),-1);
  if(nn)for(int i=0;i<(int)nn->size();i++)idx[(*nn)[i].x]=i;
  gatherdfs(t.root,zero,g,h,nn,idx);return ll;
 }
};

double fullLikelihood(Alignment&a,Tree&t,Model&m,vector<double>*g=nullptr,vector<double>*h=nullptr,vector<Engine::NniScore>*nn=nullptr){
 if(g){g->assign(t.v.size(),0);h->assign(t.v.size(),0);}
 double ll=0;int block=min(2048,max(256,int(3.0e8/(max(1,a.n-2)*m.C*(m.S*4+8)))));
 for(int offset=0;offset<a.L;offset+=block){checkBudget();Engine e(a,t,m,min(block,a.L-offset),offset,false);ll+=(g||(nn&&!nn->empty()))?e.gather(g,h,nn):e.likelihood();}
 return ll;
}
double maximize1d(function<double(double)>fn,double current,double lo,double hi,int iterations);
void fitFullModel(Alignment&a,Tree&t,Model&m){
 double before=fullLikelihood(a,t,m),x=log(m.alpha);
 maximize1d([&](double v){m.setalpha(exp(v));return fullLikelihood(a,t,m);},x,max(log(.06),x-.65),min(log(12.),x+.65),7);
 if(m.S==4)for(auto pair:vector<pair<int,int>>{{0,1},{0,2},{0,3},{1,2},{1,3}}){
  if(!timeAvailable())break;int i=pair.first,j=pair.second;x=log(m.ex[i*4+j]);
  maximize1d([&](double v){m.ex[i*4+j]=m.ex[j*4+i]=exp(v);m.update();return fullLikelihood(a,t,m);},x,max(log(.03),x-.5),min(log(40.),x+.5),5);
 }
 cerr<<"full-data model alpha "<<m.alpha<<" logL "<<before<<" -> "<<fullLikelihood(a,t,m)<<" time "<<elapsed()<<" s\n";
}
bool refineFullAlignment(Alignment&a,Tree&t,Model&m,Engine&sample,const string&output,int pass){
 cerr<<"refining all "<<a.L<<" columns in bounded site blocks\n";
 if(pass>0&&timeAvailable())fitFullModel(a,t,m);
 sample.likelihood();
 auto candidates=sample.candidates();cerr<<"full-data NNI candidates "<<candidates.size()<<"\n";
 double ll=fullLikelihood(a,t,m,nullptr,nullptr,&candidates),initial=ll;cerr<<"full-data logL "<<setprecision(12)<<ll<<" time "<<elapsed()<<" s\n";
 struct Proposal{double delta,len;int u,x,which;};vector<Proposal>proposals;
 for(const auto&c:candidates){Proposal p{-1e300,0,c.p,c.x,0};for(int w=0;w<2;w++)for(int k=0;k<Engine::NGRID;k++)if(c.scores[w][k]-ll>p.delta){p.delta=c.scores[w][k]-ll;p.len=c.times[k];p.which=w;}if(p.delta>.02)proposals.push_back(p);}
 sort(proposals.begin(),proposals.end(),[](auto a,auto b){return a.delta>b.delta;});
 Tree old=t;vector<Proposal>selected;vector<char>blocked(t.v.size(),0);
 for(auto p:proposals){int u=p.u,x=p.x,sib=t.v[u].a==x?t.v[u].b:t.v[u].a,c=t.v[x].a,d=t.v[x].b;if(blocked[u]||blocked[x]||blocked[sib]||blocked[c]||blocked[d])continue;for(int z:{u,x,sib,c,d,t.v[u].p})if(z>=0)blocked[z]=1;selected.push_back(p);}
 for(int count=selected.size();count>0&&timeAvailable();count/=2){
  t=old;for(int i=0;i<count;i++){auto p=selected[i];int u=p.u,x=p.x,sib=t.v[u].a==x?t.v[u].b:t.v[u].a,c=p.which==0?t.v[x].a:t.v[x].b;if(t.v[u].a==sib)t.v[u].a=c;else t.v[u].b=c;if(t.v[x].a==c)t.v[x].a=sib;else t.v[x].b=sib;t.v[c].p=u;t.v[sib].p=x;t.v[x].t=p.len;}
  double next=fullLikelihood(a,t,m);if(next>ll+.001){ll=next;old=t;cerr<<"accepted "<<count<<" full-data NNI moves; logL "<<ll<<"\n";break;}
 }
 t=old;t.write(output,a);
 for(int step=0;step<12&&timeAvailable();step++){
  vector<double>g,h;ll=fullLikelihood(a,t,m,&g,&h);old=t;vector<double>delta(t.v.size());double biggest=0;
  for(int u=0;u<(int)t.v.size();u++)if(t.v[u].p>=0){double len=t.v[u].t;double change=abs(g[u])<1e-6?0:h[u]<-1e-8?-g[u]/h[u]:copysign(max(.002,len*.2),g[u]);double lim=max(.002,len*.5);delta[u]=clamp(change,-lim,lim);biggest=max(biggest,abs(delta[u]));}
  if(biggest<1e-6)break;bool accepted=false;double previous=ll;
  for(double fraction:{1.,.5,.25,.125}){
   t=old;for(int u=0;u<(int)t.v.size();u++)if(t.v[u].p>=0)t.v[u].t=clamp(old.v[u].t+fraction*delta[u],MINBR,MAXBR);
   double next=fullLikelihood(a,t,m);if(next>ll+.001){ll=next;accepted=true;break;}if(!timeAvailable())break;
  }
  if(!accepted)t=old;t.write(output,a);cerr<<"full-data branch step "<<step+1<<" logL "<<ll<<" time "<<elapsed()<<" s\n";
  if(!accepted||ll-previous<.05)break;
 }
 return ll-initial>.05;
}

double maximize1d(function<double(double)>fn,double current,double lo,double hi,int iterations){
 double best=current,score=fn(current),a=lo,b=hi;
 const double g=.6180339887498948482;
 double x=b-g*(b-a),y=a+g*(b-a),fx=fn(x),fy=fn(y);
 auto keep=[&](double z,double f){if(f>score){score=f;best=z;}};keep(x,fx);keep(y,fy);
 for(int i=0;i<iterations&&timeAvailable();i++){if(fx>fy){b=y;y=x;fy=fx;x=b-g*(b-a);fx=fn(x);keep(x,fx);}else{a=x;x=y;fx=fy;y=a+g*(b-a);fy=fn(y);keep(y,fy);}}
 fn(best);return best;
}
void fitmodel(Engine&e,bool exchanges){
 double start=e.likelihood();
 double x=log(e.m.alpha);
 maximize1d([&](double v){e.m.setalpha(exp(v));return e.likelihood();},x,log(.06),log(12.),10);
 if(exchanges&&e.S==4){
  for(auto pair:vector<pair<int,int>>{{0,1},{0,2},{0,3},{1,2},{1,3}}){
   int i=pair.first,j=pair.second;double x=log(e.m.ex[i*4+j]);
   maximize1d([&](double v){e.m.ex[i*4+j]=e.m.ex[j*4+i]=exp(v);e.m.update();return e.likelihood();},x,max(log(.03),x-1.),min(log(40.),x+1.),6);
  }
  x=log(e.m.alpha);maximize1d([&](double v){e.m.setalpha(exp(v));return e.likelihood();},x,max(log(.06),x-.5),min(log(12.),x+.5),7);
 }
 cerr<<"model alpha "<<e.m.alpha<<"; logL "<<start<<" -> "<<e.likelihood();
 if(e.S==4){cerr<<"; exchangeabilities";for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)cerr<<' '<<e.m.ex[i*4+j];}cerr<<"\n";
}
double refineModel(Engine&e){
 if(e.a.n*size_t(e.L)<1500000){fitmodel(e,true);return e.likelihood();}
 Model old=e.m;double baseline=e.likelihood();
 {Engine sample(e.a,e.t,e.m,min(e.a.S==4?768:384,int(e.totalWeight)));fitmodel(sample,true);}
 Model fitted=e.m;double score=e.likelihood();
 if(score<baseline){
  bool accepted=false;
  for(double f:{.5,.25,.125}){
   e.m=old;e.m.setalpha(exp((1-f)*log(old.alpha)+f*log(fitted.alpha)));
   for(int i=0;i<e.S;i++)for(int j=0;j<e.S;j++)e.m.ex[i*e.S+j]=exp((1-f)*log(old.ex[i*e.S+j])+f*log(fitted.ex[i*e.S+j]));e.m.update();
   score=e.likelihood();if(score>=baseline){accepted=true;break;}
  }
  if(!accepted){e.m=old;score=e.likelihood();}
 }
 cerr<<"model check on search columns: logL "<<setprecision(12)<<baseline<<" -> "<<score<<"\n";return score;
}
double selectProteinFrequencies(Engine&e){
 double empiricalScore=e.sweep(false);empiricalScore=e.sweep(false);Tree empiricalTree=e.t;Model empiricalModel=e.m;
 e.m.pi.assign(lg_freq,lg_freq+20);double sum=accumulate(e.m.pi.begin(),e.m.pi.end(),0.);for(double&v:e.m.pi)v/=sum;e.m.proteinF=false;e.m.update();
 e.likelihood();refineModel(e);double fixedScore=e.sweep(false);fixedScore=e.sweep(false);
 double penalty=9.5*log(max(2.,e.totalWeight));
 if(empiricalScore>fixedScore+penalty){e.t=move(empiricalTree);e.m=move(empiricalModel);}
 double selected=e.likelihood();cerr<<"protein frequencies: LG+F logL "<<empiricalScore<<", LG logL "<<fixedScore<<"; BIC selects "<<(e.m.proteinF?"LG+F":"LG")<<"\n";return selected;
}

int main(int argc,char**argv){
 try{
  if(argc!=4)throw runtime_error("usage: treebuild alignment.fasta output.nwk threads");
  rlimit stackLimit;if(getrlimit(RLIMIT_STACK,&stackLimit)==0&&stackLimit.rlim_cur<256*size_t(1024)*1024){stackLimit.rlim_cur=min(stackLimit.rlim_max,rlim_t(256*size_t(1024)*1024));setrlimit(RLIMIT_STACK,&stackLimit);}
  nthreads=max(1,atoi(argv[3]));omp_set_num_threads(nthreads);omp_set_dynamic(0);
  if(const char*p=getenv("TREEBUILD_PAR_THRESHOLD"))parThreshold=max(0,atoi(p));
  Alignment a;a.read(argv[1]);Model model(a);
  timeLimit=a.inputN>=10000?39600.:6600.;if(const char*p=getenv("TREEBUILD_MAX_SECONDS"))timeLimit=max(1.,atof(p));
  hardLimit=timeLimit+max(15.,min(300.,timeLimit*.05));
  cerr<<"computing distances\n";Tree tree(a.n);{Distances d(a,model);tree=d.nj();}
  tree.write(argv[2],a);cerr<<"starting tree written at "<<elapsed()<<" s\n";
  if(a.n<3)return 0;
  int cap=min(a.L,int(5.0e9/((max(1,a.n-2)+5*tree.depth()+64)*model.C*(model.S*4+8))));cap=max(128,cap);
  cap=min(cap,a.S==4?12000:6144);
  if(const char*p=getenv("TREEBUILD_SITE_CAP"))cap=min(cap,max(16,atoi(p)));
  double finalDeadline=timeLimit;if(cap<a.L)timeLimit*=.6;
  Engine engine(a,tree,model,cap);double ll=engine.likelihood();cerr<<"initial logL "<<setprecision(12)<<ll<<"\n";
  if(!engine.L){timeLimit=finalDeadline;if(cap<a.L)for(int pass=0;pass<5;pass++){if(!refineFullAlignment(a,tree,model,engine,argv[2],pass)||!timeAvailable())break;}tree.write(argv[2],a);return 0;}
  int stagnant=0;
  for(int round=0;round<16&&timeAvailable();round++){
   if(round==1||round==5){
    ll=refineModel(engine);
    if(round==1&&a.S==20&&timeAvailable())ll=selectProteinFrequencies(engine);
   }
   double prev=ll;ll=engine.sweep(round>0,round>=4);tree.write(argv[2],a);
   cerr<<"sweep "<<round+1<<" logL "<<setprecision(12)<<ll<<" NNI "<<engine.moves<<" time "<<elapsed()<<" s\n";
   if(round>1&&(engine.moves==0||ll-prev<.01))stagnant++;else stagnant=0;
   if(stagnant>=2||!timeAvailable())break;
  }
  for(int pass=0;pass<2&&timeAvailable();pass++){
   double prev=ll;ll=engine.sprsweep(pass+2);tree.write(argv[2],a);
   cerr<<"SPR radius "<<pass+2<<" logL "<<setprecision(12)<<ll<<" moves "<<engine.moves<<" time "<<elapsed()<<" s\n";
   int moved=engine.moves;
   for(int j=0;j<3;j++){double old=ll;ll=engine.sweep(true,true);tree.write(argv[2],a);cerr<<"polish logL "<<ll<<" NNI "<<engine.moves<<" time "<<elapsed()<<" s\n";if(engine.moves==0&&ll-old<.05)break;}
   if(moved==0&&ll-prev<.02&&pass>0)break;
  }
  if(timeAvailable()){
   ll=refineModel(engine);
   for(int j=0;j<4&&timeAvailable();j++){double old=ll;ll=engine.sweep(true,true);tree.write(argv[2],a);cerr<<"model polish logL "<<ll<<" NNI "<<engine.moves<<" time "<<elapsed()<<" s\n";if(engine.moves==0&&ll-old<.02)break;}
  }
  Tree bestTree=tree;double bestLL=ll;mt19937_64 rng(20260909);int failures=0;
  int trials=a.n<=3?0:a.n<=200?8:a.n<=2000?5:3;
  if(const char*p=getenv("TREEBUILD_STARTS"))trials=max(0,atoi(p));
  if(a.n<=3)trials=0;
  for(int trial=0;trial<trials&&timeAvailable();trial++){
   tree=bestTree;
   if(trial<2){Distances dist(a,model);tree=dist.nj(trial==0,false);}
   else {
    int count=min(100,max(3,a.n/25));
    for(int k=0;k<count;k++){
     int x=a.n+rng()%(a.n-2);if(x==tree.root){k--;continue;}int p=tree.v[x].p;if(p<a.n){k--;continue;}
     int sib=tree.v[p].a==x?tree.v[p].b:tree.v[p].a,c=(rng()&1)?tree.v[x].a:tree.v[x].b;
     if(tree.v[p].a==sib)tree.v[p].a=c;else tree.v[p].b=c;if(tree.v[x].a==c)tree.v[x].a=sib;else tree.v[x].b=sib;tree.v[c].p=p;tree.v[sib].p=x;tree.v[x].t=max(.001,tree.v[x].t*.5);
    }
   }
   ll=engine.likelihood();
   for(int j=0;j<9&&timeAvailable();j++){
    double old=ll;ll=engine.sweep(j>0,j>=2);
    cerr<<"start "<<trial+2<<" sweep "<<j+1<<" logL "<<ll<<" NNI "<<engine.moves<<" time "<<elapsed()<<" s\n";
    if(j>=3&&engine.moves==0&&ll-old<.03)break;
   }
   if(ll>bestLL+.005){bestLL=ll;bestTree=tree;bestTree.write(argv[2],a);failures=0;}else failures++;
   if(trial>=3&&failures>=3)break;
  }
  tree=bestTree;ll=engine.likelihood();
  if(timeAvailable()&&trials>0){ll=engine.sprsweep(a.n<=2000?4:3);ll=engine.sweep(true,true);tree.write(argv[2],a);cerr<<"final search logL "<<ll<<" time "<<elapsed()<<" s\n";}
  for(int pass=0;cap>=a.L&&pass<3&&timeAvailable();pass++){
   double previous=ll;ll=refineModel(engine);ll=engine.sweep(true,true);tree.write(argv[2],a);
   cerr<<"final model polish "<<pass+1<<" logL "<<ll<<" NNI "<<engine.moves<<" time "<<elapsed()<<" s\n";
   if(engine.moves==0&&ll-previous<.05)break;
  }
  timeLimit=finalDeadline;
  if(cap<a.L)for(int pass=0;pass<5;pass++){if(!refineFullAlignment(a,tree,model,engine,argv[2],pass)||!timeAvailable())break;}
  tree.write(argv[2],a);
  cerr<<"finished "<<elapsed()<<" s\n";
 }catch(const BudgetStop&){cerr<<"time budget reached; retaining the last completed tree checkpoint\n";return 0;}
 catch(const exception&e){cerr<<"treebuild: "<<e.what()<<"\n";return 1;}
 return 0;
}
