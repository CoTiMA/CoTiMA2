// Optional joint raw-data synthesis engine; loaded lazily via Rcpp.
// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include <algorithm>
#include <vector>
#include <cmath>
#include <map>
#include <set>
#include <unordered_map>
using namespace Rcpp;
struct Moments { double n=0,x=0,y=0,xx=0,yy=0,xy=0; };
// [[Rcpp::export]]
List ctmaPRawJointCalibrate(NumericMatrix original, NumericMatrix initial,
 IntegerVector fcol, NumericVector level, NumericVector center, NumericVector scale,
 IntegerMatrix edges, NumericVector weight, List blocks, int proposals=100000,
 int seed=1, Nullable<IntegerVector> family=R_NilValue, Nullable<IntegerVector> nominalFamily=R_NilValue, bool legacy_variance=false) {
 RNGScope scope; fcol=clone(fcol); edges=clone(edges);
 NumericMatrix out=clone(initial); int nr=out.nrow(), nc=out.ncol(), nf=fcol.size(), ne=edges.nrow();
 std::vector<std::vector<int>> colfeatures(nc), adjacent(nf), observed(nc);
 for(int f=0;f<nf;f++) {fcol[f]--; colfeatures[fcol[f]].push_back(f);}
 for(int c=0;c<nc;c++)for(int r=0;r<nr;r++)if(R_finite(original(r,c)))observed[c].push_back(r);
 auto value=[&](NumericMatrix &m,int r,int f)->double {
  double v=m(r,fcol[f]); if(!R_finite(v))return NA_REAL;
  if(R_finite(level[f]))v=(v==level[f])?1.0:0.0;
  return (v-center[f])/scale[f];
 };
 auto add=[](Moments &m,double x,double y,double sign) {
  if(!R_finite(x)||!R_finite(y))return;
  m.n+=sign;m.x+=sign*x;m.y+=sign*y;m.xx+=sign*x*x;m.yy+=sign*y*y;m.xy+=sign*x*y;
 };
 std::vector<Moments> target(ne), current(ne), trial(ne);
 for(int e=0;e<ne;e++) {
  if(e%100==0)checkUserInterrupt();
  edges(e,0)--;edges(e,1)--;int a=edges(e,0),b=edges(e,1);
  adjacent[a].push_back(e);adjacent[b].push_back(e);
  int c=observed[fcol[a]].size()<observed[fcol[b]].size()?fcol[a]:fcol[b];
  for(int r:observed[c]) {add(target[e],value(original,r,a),value(original,r,b),1);add(current[e],value(out,r,a),value(out,r,b),1);}
  if(target[e].n!=current[e].n)stop("Pairwise N mismatch at initialization");
 }
 auto loss=[&](int e,const Moments &m)->double {
  const Moments &t=target[e];double n=t.n;if(n<2)return 0;
  double vx=t.xx-t.x*t.x/n, vy=t.yy-t.y*t.y/n;
  if(vx<=(legacy_variance?1e-10:1e-10*std::max(t.xx,1.0))||vy<=(legacy_variance?1e-10:1e-10*std::max(t.yy,1.0)))return 0;
  double rt=(t.xy-t.x*t.y/n)/sqrt(vx*vy);
  double ux=m.xx-m.x*m.x/n,uy=m.yy-m.y*m.y/n;
  double penalty=0,r=0;if(ux>(legacy_variance?1e-10:1e-10*std::max(m.xx,1.0))&&uy>(legacy_variance?1e-10:1e-10*std::max(m.yy,1.0)))r=(m.xy-m.x*m.y/n)/sqrt(ux*uy);else penalty=1;
  double dx=(m.x-t.x)/n,dy=(m.y-t.y)/n;
  double dxx=(m.xx-t.xx)/n,dyy=(m.yy-t.yy)/n,dxy=(m.xy-t.xy)/n;
  return weight[e]*std::min(n/100.0,1.0)*((r-rt)*(r-rt)+penalty+.02*(dx*dx+dy*dy)+.005*(dxx*dxx+dyy*dyy+dxy*dxy));
 };
 std::vector<std::vector<int>> rows,cols;std::vector<double> cumulative;double total=0;
 for(int i=0;i<blocks.size();i++) {
  List b=blocks[i];IntegerVector rr=b["rows"],cc=b["columns"];if(rr.size()<2)continue;
  std::vector<int> r(rr.begin(),rr.end()),c(cc.begin(),cc.end());for(int &z:r)z--;for(int &z:c)z--;std::sort(r.begin(),r.end());
  rows.push_back(r);cols.push_back(c);total+=r.size();cumulative.push_back(total);
 }
 // Guided proposals use synthetic, not original, longitudinal family means.
 // They change candidate selection only; every accepted move must improve the
 // same joint objective and preserve the same masks and tuple constraints.
 std::vector<int> fam(nc,-1); std::vector<double> rawmean(nc,0),rawsd(nc,1);
 if(family.isNotNull()){IntegerVector ff(family);for(int c=0;c<nc;c++)fam[c]=ff[c]-1;}
 for(int f=0;f<nf;f++)if(!R_finite(level[f])){rawmean[fcol[f]]=center[f];rawsd[fcol[f]]=scale[f];}
 int numericFamilies=0;for(int g:fam)numericFamilies=std::max(numericFamilies,g+1);
 std::vector<double> fsums((size_t)numericFamilies*nr,0);std::vector<int> fcounts((size_t)numericFamilies*nr,0);
 for(int c=0;c<nc;c++)if(fam[c]>=0)for(int r=0;r<nr;r++)if(R_finite(out(r,c))){int ix=fam[c]*nr+r;fsums[ix]+=(out(r,c)-rawmean[c])/rawsd[c];fcounts[ix]++;}
 auto role=[&](int r,int c)->double{int ix=fam[c]*nr+r;double z=(out(r,c)-rawmean[c])/rawsd[c];return fcounts[ix]>1?(fsums[ix]-z)/(fcounts[ix]-1):z;};

 std::vector<int> nfamily(nc,-1);int nominalFamilies=0;
 if(nominalFamily.isNotNull()){IntegerVector nn(nominalFamily);for(int c=0;c<nc;c++){nfamily[c]=nn[c]-1;nominalFamilies=std::max(nominalFamilies,nn[c]);}}
 std::vector<std::map<double,int>> lookup(nominalFamilies);
 int nlevels=0;
 if(nominalFamily.isNotNull()) {
  IntegerVector nn(nominalFamily);for(int c=0;c<nc;c++)nfamily[c]=nn[c]-1;
  std::vector<std::set<double>> levels(nominalFamilies);
  for(int c=0;c<nc;c++)if(nfamily[c]>=0)for(int r:observed[c])levels[nfamily[c]].insert(out(r,c));
  for(int g=0;g<nominalFamilies;g++)for(double v:levels[g])lookup[g][v]=nlevels++;
 }
 std::vector<int> ncounts((size_t)nlevels*nr,0),positions((size_t)nlevels*nr,-1),ntotals((size_t)nominalFamilies*nr,0);
 std::vector<std::vector<int>> pools(nlevels);std::vector<std::vector<double>> columnlevels(nc);
 for(int c=0;c<nc;c++)if(nfamily[c]>=0) {
  std::set<double> present;
  for(int r:observed[c]){double v=out(r,c);present.insert(v);ncounts[(size_t)lookup[nfamily[c]][v]*nr+r]++;ntotals[nfamily[c]*nr+r]++;}
  columnlevels[c]=std::vector<double>(present.begin(),present.end());
 }
 for(int l=0;l<nlevels;l++)for(int r=0;r<nr;r++)if(ncounts[(size_t)l*nr+r]>0){positions[(size_t)l*nr+r]=pools[l].size();pools[l].push_back(r);}
 auto nrole=[&](int r,int c,double v)->double{int g=nfamily[c],den=ntotals[g*nr+r]-1;return den>0?(ncounts[(size_t)lookup[g][v]*nr+r]-(out(r,c)==v?1:0))/(double)den:(out(r,c)==v?1.0:0.0);};
 auto change=[&](int r,int g,double v,int delta){int l=lookup[g][v];size_t ix=(size_t)l*nr+r;int before=ncounts[ix];ncounts[ix]+=delta;
  if(before==0&&ncounts[ix]>0){positions[ix]=pools[l].size();pools[l].push_back(r);}
  else if(before>0&&ncounts[ix]==0){int at=positions[ix],last=pools[l].back();pools[l][at]=last;positions[(size_t)l*nr+last]=at;pools[l].pop_back();positions[ix]=-1;}
 };


 // Maintain sparse positive/upper-tail pools for correlation-specific proposals.
 // These are indexed by synthetic values only; original rows are never donors.
 std::vector<bool> binaryFeature(nf,false);std::vector<double> tailCut(nf,0);
 std::vector<std::vector<int>> interests(nf),columnBlocks(nc);
 std::vector<std::unordered_map<int,int>> ipos(nf);
 for(int b=0;b<(int)rows.size();b++)for(int c:cols[b])columnBlocks[c].push_back(b);
 for(int f=0;f<nf;f++) {
  binaryFeature[f]=R_finite(level[f]);
  if(!binaryFeature[f]){bool ok=true;for(int r:observed[fcol[f]])if(original(r,fcol[f])!=0&&original(r,fcol[f])!=1){ok=false;break;}binaryFeature[f]=ok;}
  if(!binaryFeature[f]){std::vector<double> v;for(int r:observed[fcol[f]])v.push_back(std::abs(value(original,r,f)));int k=std::min((int)(.99*v.size()),(int)v.size()-1);std::nth_element(v.begin(),v.begin()+k,v.end());tailCut[f]=v[k];}
 }
 auto interesting=[&](int f,double raw)->bool{if(!R_finite(raw))return false;if(R_finite(level[f]))return raw==level[f];if(binaryFeature[f])return raw==1;return std::abs((raw-center[f])/scale[f])>=tailCut[f];};
 for(int f=0;f<nf;f++)for(int r:observed[fcol[f]])if(interesting(f,out(r,fcol[f]))){ipos[f][r]=interests[f].size();interests[f].push_back(r);}
 auto updateInterest=[&](int f,int r,double old,double now){bool a=interesting(f,old),b=interesting(f,now);if(a==b)return;if(b){ipos[f][r]=interests[f].size();interests[f].push_back(r);}else{int at=ipos[f].at(r),last=interests[f].back();interests[f][at]=last;ipos[f][last]=at;interests[f].pop_back();ipos[f].erase(r);}};
 std::vector<double> edgePrimary(ne),edgeNominal(ne);double totalPrimary=0,totalNominal=0;
 int targetedProposals=0,targetedAccepted=0;
 std::vector<int> mark(ne,0),moved(nc,0);std::vector<double> losses(ne);double start=0;
 for(int e=0;e<ne;e++){losses[e]=loss(e,current[e]);start+=losses[e];}
 int accepted=0;double overall=start;
 for(int it=1;it<=proposals;it++) {
  if(it%10000==0)checkUserInterrupt();
  double u=R::runif(0,total);int b=std::lower_bound(cumulative.begin(),cumulative.end(),u)-cumulative.begin();
  int size=rows[b].size(),i=std::min((int)R::runif(0,size),size-1),j=std::min((int)R::runif(0,size-1),size-2);if(j>=i)j++;
  int r1=rows[b][i],r2=rows[b][j];bool targeted=false;
  if(it==1||it%5000==0){totalPrimary=totalNominal=0;for(int e=0;e<ne;e++){double w=std::pow(std::max(losses[e],0.0)/std::max(weight[e],.05),1.25);if(R_finite(level[edges(e,0)])||R_finite(level[edges(e,1)]))totalNominal+=w;else totalPrimary+=w;edgePrimary[e]=totalPrimary;edgeNominal[e]=totalNominal;}}
  if(R::runif(0,1)<.60 && totalPrimary+totalNominal>0) {
   bool nom=R::runif(0,1)<.5;if(totalNominal==0)nom=false;if(totalPrimary==0)nom=true;
   auto &cum=nom?edgeNominal:edgePrimary;double totalE=nom?totalNominal:totalPrimary;
   int e=std::lower_bound(cum.begin(),cum.end(),R::runif(0,totalE))-cum.begin();
   int fa=edges(e,0),fb=edges(e,1);if(R::runif(0,1)<.5)std::swap(fa,fb);
   const Moments &t=target[e];const Moments &m=current[e];double tvx=t.xx-t.x*t.x/t.n,tvy=t.yy-t.y*t.y/t.n;
   double mvx=m.xx-m.x*m.x/m.n,mvy=m.yy-m.y*m.y/m.n;
   if(tvx>1e-10&&tvy>1e-10){double rt=(t.xy-t.x*t.y/t.n)/sqrt(tvx*tvy),rc=mvx>1e-10&&mvy>1e-10?(m.xy-m.x*m.y/m.n)/sqrt(mvx*mvy):0;double direction=rt>=rc?1:-1;
    int anchor=-1;double best=-1e100;
    for(int q=0;q<48;q++){auto &pool=(binaryFeature[fa]||q<24)&&interests[fa].size()?interests[fa]:observed[fcol[fa]];int r=pool[std::min((int)R::runif(0,pool.size()),(int)pool.size()-1)];double av=value(out,r,fa),bv=value(out,r,fb);if(!R_finite(av)||!R_finite(bv))continue;double score=binaryFeature[fa]?-direction*bv:std::abs(av-rt*bv);if(score>best){best=score;anchor=r;}}
    if(anchor>=0){int group=-1;for(int g:columnBlocks[fcol[fa]])if(std::binary_search(rows[g].begin(),rows[g].end(),anchor)){group=g;break;}
     if(group>=0&&std::find(cols[group].begin(),cols[group].end(),fcol[fb])==cols[group].end()){
      double av=value(out,anchor,fa),bv=value(out,anchor,fb);int partner=-1;best=0;
      for(int q=0;q<96;q++){auto &pool=q<64&&interests[fb].size()?interests[fb]:rows[group];int r=pool[std::min((int)R::runif(0,pool.size()),(int)pool.size()-1)];if(r==anchor||!std::binary_search(rows[group].begin(),rows[group].end(),r))continue;double a2=value(out,r,fa),b2=value(out,r,fb);if(!R_finite(a2)||!R_finite(b2))continue;double score=direction*(a2-av)*(bv-b2);if(score>best){best=score;partner=r;}}
      if(partner>=0){r1=anchor;r2=partner;b=group;size=rows[b].size();targeted=true;targetedProposals++;}
     }
    }
   }
  }
  if(targeted) {} else if(nominalFamily.isNotNull() && R::runif(0,1)<.35) {
   std::vector<int> focus;for(int c:cols[b])if(nfamily[c]>=0&&R_finite(out(r1,c)))focus.push_back(c);
   if(focus.size()) {
    int c=focus[std::min((int)R::runif(0,focus.size()),(int)focus.size()-1)];
    double code=columnlevels[c][std::min((int)R::runif(0,columnlevels[c].size()),(int)columnlevels[c].size()-1)];
    auto &pool=pools[lookup[nfamily[c]][code]];double best=-1;
    for(int q=0;q<48&&pool.size();q++){int r=pool[std::min((int)R::runif(0,pool.size()),(int)pool.size()-1)];if(!R_finite(out(r,c))||out(r,c)!=code||!std::binary_search(rows[b].begin(),rows[b].end(),r))continue;double score=1-nrole(r,c,code);if(score>best){best=score;r1=r;}}
    code=out(r1,c);auto &partners=pools[lookup[nfamily[c]][code]];best=-1e100;
    for(int q=0;q<64;q++){int r=q<48&&partners.size()?partners[std::min((int)R::runif(0,partners.size()),(int)partners.size()-1)]:rows[b][std::min((int)R::runif(0,size),size-1)];if(r==r1||!std::binary_search(rows[b].begin(),rows[b].end(),r))continue;double other=out(r,c);double score=nrole(r1,c,other)-nrole(r1,c,code)+nrole(r,c,code)-nrole(r,c,other);if(score>best){best=score;r2=r;}}
   }
  } else if(family.isNotNull() && R::runif(0,1)<.65) {
   std::vector<int> focus;for(int c:cols[b])if(fam[c]>=0&&R_finite(out(r1,c)))focus.push_back(c);
   if(focus.size()) {
    int c=focus[std::min((int)R::runif(0,focus.size()),(int)focus.size()-1)];double best=-1;
    for(int q=0;q<24;q++){int r=rows[b][std::min((int)R::runif(0,size),size-1)];double z=(out(r,c)-rawmean[c])/rawsd[c];double score=std::abs(z-role(r,c));if(score>best){best=score;r1=r;}}
    double z1=(out(r1,c)-rawmean[c])/rawsd[c],role1=role(r1,c);best=-1e100;
    for(int q=0;q<48;q++){int r=rows[b][std::min((int)R::runif(0,size),size-1)];if(r==r1)continue;double z=(out(r,c)-rawmean[c])/rawsd[c];double score=(z-z1)*(role1-role(r,c));if(score>best){best=score;r2=r;}}
   }
  }
  if(r1==r2)continue;
  std::vector<int> active;bool different=false;
  for(int c:cols[b]) {
   moved[c]=it;double a=out(r1,c),z=out(r2,c);if(!R_finite(a)||a==z)continue;different=true;
   for(int f:colfeatures[c]) {double v1=value(out,r1,f),v2=value(out,r2,f);if(v1==v2)continue;
    for(int e:adjacent[f])if(mark[e]!=it){mark[e]=it;active.push_back(e);}
   }
  }
  if(!different)continue;
  double delta=0;
  for(int e:active) {
   int a=edges(e,0),b2=edges(e,1);Moments m=current[e];
   double a1=value(out,r1,a),a2=value(out,r2,a),b1=value(out,r1,b2),b22=value(out,r2,b2);
   double na1=moved[fcol[a]]==it?a2:a1,na2=moved[fcol[a]]==it?a1:a2;
   double nb1=moved[fcol[b2]]==it?b22:b1,nb2=moved[fcol[b2]]==it?b1:b22;
   add(m,a1,b1,-1);add(m,a2,b22,-1);add(m,na1,nb1,1);add(m,na2,nb2,1);
   trial[e]=m;delta+=loss(e,m)-losses[e];
  }
  if(delta < -1e-12) {
   for(int c:cols[b]){double z=out(r1,c);for(int f:colfeatures[c]){updateInterest(f,r1,z,out(r2,c));updateInterest(f,r2,out(r2,c),z);}if(nfamily[c]>=0&&R_finite(z)&&z!=out(r2,c)){int g=nfamily[c];double v1=z,v2=out(r2,c);change(r1,g,v1,-1);change(r1,g,v2,1);change(r2,g,v2,-1);change(r2,g,v1,1);}if(fam[c]>=0&&R_finite(z)){double delta=(out(r2,c)-z)/rawsd[c];fsums[fam[c]*nr+r1]+=delta;fsums[fam[c]*nr+r2]-=delta;}out(r1,c)=out(r2,c);out(r2,c)=z;}
   for(int e:active){current[e]=trial[e];losses[e]=loss(e,current[e]);}
   accepted++;if(targeted)targetedAccepted++;overall+=delta;
  }
 }
 NumericVector target_r(ne,NA_REAL),result_r(ne,NA_REAL),ns(ne);
 for(int e=0;e<ne;e++) {
  auto cor=[&](const Moments &m)->double{double vx=m.xx-m.x*m.x/m.n,vy=m.yy-m.y*m.y/m.n;return m.n>1&&vx>(legacy_variance?1e-10:1e-10*std::max(m.xx,1.0))&&vy>(legacy_variance?1e-10:1e-10*std::max(m.yy,1.0))?(m.xy-m.x*m.y/m.n)/sqrt(vx*vy):NA_REAL;};
  target_r[e]=cor(target[e]);result_r[e]=cor(current[e]);ns[e]=target[e].n;
 }
 return List::create(_["targeted_proposals"]=targetedProposals,_["targeted_accepted"]=targetedAccepted,_["data"]=out,_["initial_loss"]=start,_["final_loss"]=overall,_["accepted"]=accepted,_["proposals"]=proposals,_["target_r"]=target_r,_["result_r"]=result_r,_["N"]=ns);
}
