// Local two-way clustering of reads against nearby biallelic markers.
// Markers within the block being evaluated do not vote on its read tags.
constexpr int CHUNK=512;
struct Marker {
    int position;
    vector<pair<int,int>> labels;
};
struct PhaseTable {
    int start=0;
    vector<signed char> tags;
    size_t stride=0;
    int get(int p,int rd) const {return tags.empty()?0:tags[(p-start)/CHUNK*stride+rd];}
    void build(int lo,int hi,const vector<Read> &reads,const vector<Column>& pile) {
        start=lo;
        vector<Marker> markers;
        vector<int> active;
        int last=lo-100,j=0;
        for(int p=lo;p<hi;p++) {
            auto &c=pile[p-lo];
            int dp=c.depth(),rc=code(genome[p]);
            if(dp<9 || dp>180 || c.cnt[rc]*4<dp || c.cnt[rc]*4>dp*3 || p<last+20) continue;
            int alt=rc;
            for(int b=0;b<4;b++) if(b!=rc && (alt==rc || c.cnt[b]>c.cnt[alt])) alt=b;
            if(alt==rc || c.cnt[alt]*4<dp || c.cnt[alt]+c.cnt[rc]<.9*dp) continue;
            active.erase(remove_if(active.begin(),active.end(),[&](int i){return reads[i].end<=p;}),active.end());
            while(j<(int)reads.size() && reads[j].start<=p) {
                if(reads[j].end>p) active.push_back(j);
                j++;
            }
            Marker m{p,{}};
            int count[2][2]{};
            for(int i:active) {
                const auto &r=reads[i];
                if(r.mq<10 || (r.flag&2048)) continue;
                int idx=r.index(p);
                if(idx<0 || r.q[idx]<(platform==ONT?10:8)) continue;
                int s=r.seq[idx]==bases[alt]?1:r.seq[idx]==bases[rc]?-1:0;
                if(s) {count[s>0][r.rev()]++;m.labels.emplace_back(i,s);}
            }
            int a=count[0][0]+count[0][1],b=count[1][0]+count[1][1];
            if(min(a,b)<3 || min(a,b)<.21*dp || a+b<.62*dp) continue;
            if(platform==ONT && (!count[1][0] || !count[1][1])) continue;
            markers.push_back(move(m));last=p;
        }
        if(markers.empty()) return;
        int n=(hi-lo+CHUNK-1)/CHUNK;
        stride=reads.size();
        tags.assign(stride*n,0);
        vector<int> votes(stride),avail(stride);
        vector<pair<int,int>> use;
        int first=0;
        for(int k=0;k<n;++k) {
            int p=lo+CHUNK*k,end=p+CHUNK;
            while(first<(int)markers.size() && markers[first].position<p-24000) first++;
            use.clear();
            for(int i=first;i<(int)markers.size() && markers[i].position<end+24000;i++) {
                auto &m=markers[i];
                if(m.position>=p-30 && m.position<end+30) continue;
                int a=0,b=0;
                for(auto [id,s]:m.labels) if(reads[id].start<end && reads[id].end>p)
                    (s>0?a:b)++;
                if(min(a,b)>=2) use.emplace_back(-(a+b+min(a,b)*2)+abs(m.position-p)/900,i);
            }
            if(use.empty()) continue;
            sort(use.begin(),use.end());
            fill(votes.begin(),votes.end(),0);
            fill(avail.begin(),avail.end(),0);
            for(unsigned z=0;z<min(size_t(32),use.size());z++) {
                auto &m=markers[use[z].second];
                int pos=0,neg=0;
                for(auto [id,s]:m.labels) if(votes[id]) (s*votes[id]>0?pos:neg)++;
                if(z && (max(pos,neg)<4 || min(pos,neg)*4>max(pos,neg))) continue;
                for(auto [id,s]:m.labels) {votes[id]+=pos>=neg?s:-s;avail[id]++;}
            }
            for(size_t i=0;i<stride;++i) if(abs(votes[i])*2>avail[i])
                tags[k*stride+i]=votes[i]>0?1:-1;
        }
    }
};
struct Split {
    double left=0,right=0;
    void add(int tag,double w) {
        if(tag<0) left+=w;
        if(tag>0) right+=w;
    }
    double n() const {return left+right;}
    // Concordance with a diploid split versus random mixing.
    double evidence(const Split &other) const {
        double x=left+other.right,y=right+other.left;
        if(n()<1 || other.n()<1 || min(left+other.left,right+other.right)<2) return 0;
        return min(12.,max(x,y)*.61-min(x,y)*1.95);
    }
};
inline double divergence(double a,double b,double f) {
    double n=a+b;
    if(n<.01) return 0;
    return a*log(max(a,.0001)/(n*f))+b*log(max(b,.0001)/(n*(1-f)));
}
inline double bias(const Stats &a,const Stats &b) {
    double f=(a.fwd+b.fwd+.01)/(a.total+b.total+.02);
    return divergence(a.fwd,a.reverse(),f)+divergence(b.fwd,b.reverse(),f);
}
