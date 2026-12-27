// Reproduce the simulation with a C++17 compiler. No network or external packages.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
using namespace std;
using Vec = vector<int>;
using Real = vector<double>;
constexpr int DRAWS=199, REPS=1600;
constexpr double L=3, alpha=.05;
struct Rng {
    mt19937_64 engine;
    explicit Rng(uint64_t seed): engine(seed) {}
    double u(){return (double(engine()>>11)+.5)*0x1p-53;}
};
// Table indexed by t = Y + K. Remove forced totals t=0,R+1.
struct Table {
    int r;
    Vec m,x;
    explicit Table(int r):r(r),m(r+1),x(r+1){}
    void add(int y,int k){
        if(y+k>0 && y+k<=r){m[y+k]++;x[y+k]+=y;}
    }
};
// Binomial probabilities normalized relative to a mode.
struct Bin {
    Real p,cdf;
    void init(int n, double odds){
        p.resize(n+1); cdf.resize(n+1);
        int mode=min(n,int((n+1)*odds/(1+odds)));
        p[mode]=1;
        for(int k=mode;k<n;++k)p[k+1]=p[k]*odds*(n-k)/(k+1);
        for(int k=mode;k>0;--k)p[k-1]=p[k]/odds*k/(n-k+1);
        partial_sum(p.begin(),p.end(),cdf.begin());
    }
    int draw(Rng &g)const{
        return int(lower_bound(cdf.begin(),cdf.end(),g.u()*cdf.back())-cdf.begin());
    }
};
// Conditional sampler. Exponential tilting cancels upon fixing sum X_t.
// Choose the stratum with largest variance as rejection pivot.
struct Sampler {
    vector<Bin> bins;
    int pivot=0, target;
    Vec active;
    Sampler(const Table &a,double lambda, bool fixed):bins(a.r+1) {
        target=accumulate(a.x.begin(),a.x.end(),0);
        int total=accumulate(a.m.begin(),a.m.end(),0);
        for(int t=1;t<=a.r;++t)if(a.m[t])active.push_back(t);
        if(fixed){
            if(!target || target==total || active.size()<2){active.clear();return;}
            double lo=1e-8,hi=1e8;
            for(int k=0;k<65;++k){
                lambda=sqrt(lo*hi);
                double s=0;
                for(int t:active)s+=a.m[t]*t/(t+lambda*(a.r+1-t));
                if(s>target)lo=lambda;else hi=lambda;
            }
        }
        double best=-1;
        for(int t:active){
            double odds=t/(lambda*(a.r+1-t));
            bins[t].init(a.m[t],odds);
            double v=a.m[t]*odds/pow(1+odds,2);
            if(fixed && v>best){best=v;pivot=t;}
        }
    }
    bool draw(Rng &g, Vec &x)const{
        if(active.empty())return false;
        for(;;){
            int left=target;
            for(int t:active)if(t!=pivot){x[t]=bins[t].draw(g);left-=x[t];}
            if(!pivot)return true;
            if(left>=0 && left<int(bins[pivot].p.size()) && g.u()<=bins[pivot].p[left]){
                x[pivot]=left;
                return true;
            }
        }
    }
};
// Max absolute cross-product on integer counts, and a directional trend.
pair<int64_t,int> scores(const Table &a,const Vec &x){
    int64_t v=0;
    int trend=0;
    for(int t=1;t<=a.r;++t){
        trend-=t*x[t];
        if(!a.m[t])continue;
        for(int s=1;s<t;++s)if(a.m[s]){
            int64_t diff=int64_t(x[s])*(a.r+1-s)*t*(a.m[t]-x[t])
                        -int64_t(x[t])*(a.r+1-t)*s*(a.m[s]-x[s]);
            v=max(v,int64_t(abs(diff)));
        }
    }
    return {v,trend};
}
bool moment(const Table &a, int n, int cap){
    // Intersect the intervals for the affine constraints. Truncate at R.
    int m=min(a.r,cap);
    double h=n*(1+L)*sqrt(log(4*m/alpha)/(2*n)),lo=1,hi=L;
    Real f(a.r+1,1);
    for(int j=0;j<m;++j){
        double u=0,v=0;
        for(int t=1;t<=a.r;++t){
            u+=a.x[t]*(a.r+1-t)*f[t]/(a.r-j);
            v+=(a.m[t]-a.x[t])*t*f[t]/(a.r-j);
            f[t]*=max(0,t-1-j)/double(a.r-j);
        }
        if(u==0){if(v>h)return true;}
        else {lo=max(lo,(v-h)/u);hi=min(hi,(v+h)/u);}
    }
    return lo>hi;
}
Vec evaluate(const Table &a,int n,int m,double known,Rng &g,const vector<int64_t> &score){
    auto observed=scores(a,a.x);
    int cv=1,ct=1,ck=1,cl=1;
    auto lr=[&](const Vec &v){return inner_product(v.begin(),v.end(),score.begin(),int64_t(0));};
    auto lo=lr(a.x);
    Sampler conditional(a,known,true),oracle(a,known,false);
    Vec x(a.r+1);
    for(int i=0;i<DRAWS;++i){
        if(conditional.draw(g,x)){
            auto b=scores(a,x);
            cv+=b.first>=observed.first;
            ct+=b.second>=observed.second;
            cl+=lr(x)>=lo;
        }else{++cv;++ct;++cl;}
        if(!oracle.draw(g,x)||accumulate(x.begin(),x.end(),0)<=oracle.target)++ck;
    }
    return {cv<=10,ct<=10,min(cv,ct)<=5,ck<=10,int(moment(a,n,m)),cl<=10};
}
// Draw studies directly from the visible joint law, with 32 baseline points.
struct Design {
    int n,r,m;
    string family,kind;
    double d,lambda;
    Real cumulative;
    vector<int64_t> score;
    Design(int n,int r,int m,string f,string k,double d,double l):
        n(n),r(r),m(m),family(f),kind(k),d(d),lambda(l),cumulative(2*(r+1),0.) {
        for(int i=0;i<32;++i){
            double z=(i+.5)/32.;
            if(f=="edge")z=z<.5 ? z/50. : 1.-(1.-z)/50.;
            if(f=="flat")z=.5;
            double F=(1-d)*z+d*pow(z,m);
            if(k=="geometric")F=((1-d)*z+pow(d*z,m)*(1-z))/(1-d*z);
            if(k=="mismatch")F=z*z;
            double ratio=k=="varying" ? 1+2*z : l;
            double mu=F/(F+ratio*(1-F));
            Bin bin; bin.init(r,z/(1-z));
            for(int j=0;j<=r;++j)for(int y=0;y<=1;++y)
                cumulative[2*j+y]+=bin.p[j]/bin.cdf.back()*(y?mu:1-mu)/32.;
        }
        // Rounded conditional log likelihood weights. On null rows use a
        // fixed design alternative of a 10 percent budget-five mixture.
        if(k=="null")score=Design(n,r,5,f,"fixed",.1,2.).score;
        else {
            score.push_back(0);
            for(int t=1;t<=r;++t){
                double odds=cumulative[2*t-1]/cumulative[2*t];
                score.push_back(llround(1e8*log(odds*(r+1-t)/t)));
            }
        }
        partial_sum(cumulative.begin(),cumulative.end(),cumulative.begin());
        assert(abs(cumulative.back()-1)<1e-10); cumulative.back()=1;
    }
    void run(int id)const{
        Rng population(415271+id),resampling(912582+id);
        Vec sums(6);
        for(int rep=0;rep<REPS;++rep){
            Table a(r);
            for(int i=0;i<n;++i){
                int cell=int(lower_bound(cumulative.begin(),cumulative.end(),population.u())-cumulative.begin());
                a.add(cell%2,cell/2);
            }
            Vec hits=evaluate(a,n,m,lambda,resampling,score);
            for(int j=0;j<6;++j)sums[j]+=hits[j];
        }
        cout<<id<<","<<family<<","<<kind<<","<<n<<","<<r<<","<<m<<","<<d<<","<<lambda<<","<<REPS;
        for(int v:sums)cout<<","<<v;
        cout<<endl;
    }
};
#ifndef MATCHING_DESIGN
int main(int argc,char**argv){
    if(argc>1){
        // Read R,n,cap,lambda and the R pairs (cell total, archived failures).
        int r,n,m;
        double l;
        while(cin>>r>>n>>m>>l){
            Table a(r);
            for(int t=1;t<=r;++t)cin>>a.m[t]>>a.x[t];
            Rng engine(127835);
            auto obs=scores(a,a.x);
            cout<<obs.first<<" "<<obs.second<<" "<<int(moment(a,n,m));
            Sampler sampler(a,l,true);
            Vec x(r+1),hist(2*n+1);
            if(r==2){
                for(int j=0;j<100000;++j){
                    bool ok=sampler.draw(engine,x); assert(ok);hist[x[1]]++;
                }
                for(int j=0;j<=a.m[1];++j)cout<<" "<<hist[j];
            }
            cout<<endl;
        }
        return 0;
    }
    vector<Design> grid;
    for(int n:{250,2000}){
        for(double l:{1.,2.})grid.emplace_back(n,5,5,"wide","null",0.,l);
        for(double d:{.1,.4})for(int m:{5,20})
            grid.emplace_back(n,5,m,"wide","fixed",d,2.);
        for(double d:{.1,.4})grid.emplace_back(n,5,5,"wide","geometric",d,1.);
        grid.emplace_back(n,5,5,"edge","null",0.,2.);
        grid.emplace_back(n,5,5,"edge","fixed",.4,2.);
    }
    for(int r:{1,2,3,4,6,9,20})
        grid.emplace_back(2000,r,3,"wide","fixed",.4,2.);
    grid.emplace_back(2000,5,5,"flat","fixed",.4,1.);
    grid.emplace_back(2000,5,5,"wide","varying",0.,1.);
    grid.emplace_back(2000,5,5,"wide","mismatch",0.,1.);
    for(int r:{4,6,8,9,10,20})
        grid.emplace_back(2000,r,5,"wide","fixed",.1,2.);
    for(int r:{19,20,21})
        grid.emplace_back(2000,r,20,"wide","fixed",.1,2.);
    cout<<"id,baseline,budget,n,R,M,d,lambda,reps,cross,trend,combined,known,moment,matched"<<endl;
    for(size_t i=0;i<grid.size();++i)grid[i].run(int(i+1));
}
#endif
