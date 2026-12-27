// New matching experiments with a separate population stream per design.
// Share the audited conditional sampler and scores with the broader grid.
#define MATCHING_DESIGN
#include "calibrate.cpp"

int main() {
    constexpr int draws=999, repeats=10000;
    int id,n,ratio;
    cout << "id,n,lambda,repeats,draws,cross,trend,both,known,L3\n";
    while(cin >> id >> n >> ratio){
        // Python supplies rationally constructed visible cell probabilities
        // rounded to doubles, in order (k,y), k=0,...,5 and y=0,1.
        Real p(12);
        for(double &v:p) {cin>>v; assert(cin && v>0);}
        partial_sum(p.begin(),p.end(),p.begin());
        assert(abs(p.back()-1)<1e-12); p.back()=1;
        uint64_t seed=62804230+10*id;
        Rng g(seed), cond(seed+1), known(seed+2), ceiling(seed+3);
        Vec count(5);
        for(int rep=0;rep<repeats;rep++){
            Table a(5);
            for(int j=0;j<n;j++){
                int i=int(lower_bound(p.begin(),p.end(),g.u())-p.begin());
                a.add(i%2,i/2);
            }
            auto obs=scores(a,a.x);
            int x=1,t=1,k=1,l=1;
            Sampler fixed(a,ratio,true), documented(a,ratio,false), limit(a,3,false);
            Vec y(6);
            for(int j=0;j<draws;j++){
                if(fixed.draw(cond,y)){
                    auto trial=scores(a,y);
                    x+=trial.first>=obs.first;
                    t+=trial.second>=obs.second;
                } else { x++; t++; }
                if(!documented.draw(known,y) ||
                   accumulate(y.begin(),y.end(),0)<=documented.target) k++;
                if(!limit.draw(ceiling,y) ||
                   accumulate(y.begin(),y.end(),0)<=limit.target) l++;
            }
            count[0]+=x<=50;
            count[1]+=t<=50;
            count[2]+=min(x,t)<=25;
            count[3]+=k<=50;
            count[4]+=l<=50;
        }
        cout<<id<<","<<n<<","<<ratio<<","<<repeats<<","<<draws;
        for(int y:count)cout<<","<<y;
        cout<<endl;
    }
}
