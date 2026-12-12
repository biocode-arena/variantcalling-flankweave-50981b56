// Conditional length distributions for single-base runs in the long reads.
// Row k describes length observations at reference runs of length k.
// Pool the two strands after complementing the reverse reads.
constexpr int NLEN=30;
struct RunData {
    double hist[4][NLEN][NLEN]{};
    void merge(const RunData &other) {
        for(int b=0;b<4;b++) for(int k=1;k<NLEN;k++) for(int y=0;y<NLEN;y++)
            hist[b][k][y]+=other.hist[b][k][y];
    }
    void sample(int lo,int hi,const vector<Read> &reads) {
        int begin=max(1,lo),end=min(hi,nref-1);
        int j=0;
        vector<int> active;
        for(int l=begin;l<end;) {
            int r=l+1;
            char c=genome[l];
            while(r<end && genome[r]==c) ++r;
            int k=r-l;
            if(k>=2 && (k>=4 || (l%16==3)) && k<NLEN && c!='N' && genome[l-1]!=c && genome[r]!=c) {
                active.erase(remove_if(active.begin(),active.end(),[&](int id){return reads[id].end<=r;}),active.end());
                while(j<(int)reads.size() && reads[j].start<l) {
                    if(reads[j].end>r && reads[j].mq>=15) active.push_back(j);
                    ++j;
                }
                if(active.size()<=100) {
                    int samples[100],nreads=0,same=0;
                    for(int id:active) {
                        const Read &t=reads[id];
                        int a=t.index(l-1);
                        if(a<0) continue;
                        int b=t.index(r);
                        int y=b-a-1;
                        if(y<0 || y>=NLEN || t.seq[a]!=genome[l-1] || t.seq[b]!=genome[r]) continue;
                        int mismatch=0;
                        for(int p=a+1;p<b;p++) mismatch+=t.seq[p]!=c;
                        if(!mismatch) {
                            samples[nreads++]=(code(c)^(t.rev()?2:0))*NLEN+y;
                            same+=y==k;
                        }
                    }
                    // Reduce the influence of loci that appear polymorphic on
                    // the expected distribution for an unchanged run. Very long
                    // runs can be inaccurate even when the genotype is fixed.
                    double w=1;
                    if(nreads>=8 && k<=(platform==ONT?6:14)) {
                        if(same*4<nreads) w=.125;
                        else if(same*2<=nreads) w=.5;
                    }
                    for(int i=0;i<nreads;i++)
                        hist[samples[i]/NLEN][k][samples[i]%NLEN]+=w;
                }
            }
            l=r;
        }
    }
};
struct RunModel {
    RunData data;
    double law[4][NLEN][NLEN]{};
    double prior(int k,int y) const {
        if(k==0) return y==0?.995:.005*pow(.1,y-1);
        bool noisy=platform==ONT;
        double del=noisy?min(.36,.006*exp(min(k,11)*.4)):min(.20,.001*exp(min(k,21)*.26));
        double ins=noisy?min(.18,.003*exp(min(k,11)*.39)):min(.14,.001*exp(min(k,21)*.24));
        double stutter=noisy?clamp(.035*(k-3),.065,.6):clamp(.02*(k-5),.025,.4);
        if(y==k) return 1-del-ins;
        return (y<k?del:ins)*(1-stutter)*pow(stutter,abs(y-k)-1);
    }
    void update() {
        for(int b=0;b<4;b++) for(int k=0;k<NLEN;k++) {
            double mass=0;
            double n=0;
            for(int y=0;y<NLEN;y++) n+=data.hist[b][k][y];
            // Common short runs are abundant. For sparse longer runs increase
            // regularization since a sizeable fraction may contain variation.
            double reg=(k<9?450.:140.)+n*clamp(.025*(k-6),.02,.65);
            for(int y=0;y<NLEN;y++) {
                double v=data.hist[b][k][y]+reg*prior(k,y);
                law[b][k][y]=v; mass+=v;
            }
            for(int y=0;y<NLEN;y++) law[b][k][y]=max(.00003,law[b][k][y]/mass);
        }
    }
};
RunModel lengths;
struct RunEvidence {
    double obs[2][3][NLEN]{};
    Stats bins[NLEN],all;
    Split phased[NLEN];
    int base;
    explicit RunEvidence(int b):base(b) {}
    void add(const Read &t,int tag,int n,double w) {
        obs[t.rev()][tag+1][n]+=w;
        bins[n].add(t,w);all.add(t,w);phased[n].add(tag,w);
    }
    double likelihood(int a,int b,const vector<int>& occupied) const {
        double logp=0;
        for(int rev=0;rev<2;rev++) {
            int code=base^(rev*2);
            for(int y:occupied) {
                double x1=lengths.law[code][a][y],x2=lengths.law[code][b][y];
                if(a==b) {
                    logp+=(obs[rev][0][y]+obs[rev][1][y]+obs[rev][2][y])*log(x1);
                } else {
                    if(obs[rev][1][y]) logp+=obs[rev][1][y]*log(.5*(x1+x2));
                    if(obs[rev][0][y]) logp+=obs[rev][0][y]*log(.93*x1+.07*x2);
                    if(obs[rev][2][y]) logp+=obs[rev][2][y]*log(.07*x1+.93*x2);
                }
            }
        }
        return logp;
    }
    pair<int,int> decide(int k,double &score) const {
        const bool noisy=platform==ONT;
        const double dp=all.total;
        vector<int> candidate{k},occupied;
        int mode=k;
        for(int n=0;n<NLEN;n++) {
            if(bins[n].total>0) occupied.push_back(n);
            if(bins[n].total>bins[mode].total) mode=n;
            if(n!=k && bins[n].total>=max(2.6,.10*dp)) candidate.push_back(n);
        }
        double baseline=likelihood(k,k,occupied);
        pair<int,int> gt={k,k};
        score=0;
        double trust=clamp(38./max(1.,dp),.3,1.);
        for(size_t i=0;i<candidate.size();i++) for(size_t j=i;j<candidate.size();j++) {
            int a=candidate[i],b=candidate[j];
            if(a==k && b==k) continue;
            double u=bins[a].total,v=bins[b].total;
            bool het=a!=b;
            bool two=het && a!=k;
            double link=het?phased[a].evidence(phased[b]):0;
            bool linked=link>=3;
            int alt=a==k?b:u>v?a:b;
            auto &m=bins[alt];
            double share=m.total/dp;
            if(m.good<1.4 && m.total<5) continue;
            if(het && (min(u,v)<1.5 || (!linked && min(u,v)<.185*max(u,v)))) continue;
            if(!het && mode!=alt && bins[mode].total>1.28*m.total) continue;
            if(!het && u<dp*(k>=12?.28:.42)) continue;
            if(het && share<(linked?.15:noisy?.265:.22) && k<12) continue;
            if(het && two && (min(u,v)<.12*dp || max(u,v)<.24*dp)) continue;
            if(het && link<-3. && min(u,v)<.65*max(u,v)) continue;
            Stats rest=all;
            rest.total-=m.total;rest.fwd-=m.fwd;
            double strand=rest.total>0?bias(m,rest):0;
            if(!linked && (strand>6 || (m.stranded() && rest.total>=6 && m.total<9))) continue;
            double ll=likelihood(a,b,occupied);
            if(het) ll=max(ll,likelihood(b,a,occupied))-.45;
            double penalty=noisy?clamp(12.-.81*k,2.3,10.):clamp(10.-.65*k,1.8,8.);
            if(!het) penalty+=.6;
            if(two) penalty+=k>=9?1.8:5.;
            if(!linked) penalty+=max(0.,strand-1.3)*(noisy?1.45:.85);
            if(het && !linked && noisy && k<10 && share<.34) penalty+=2;
            double gain=(ll-baseline)*trust-penalty;
            if(gain>score) {score=gain;gt={a,b};}
        }
        return gt;
    }
};
