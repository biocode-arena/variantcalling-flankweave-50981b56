bool Tile::homopolymer(const Locus &g,const vector<const Read*> &active) {
    int k=g.r-g.l;
    if(k<2 || k>=NLEN) return false;
    char c=genome[g.l];
    for(int j=g.l+1;j<g.r;j++) if(genome[j]!=c) return false;
    if(genome[g.l-1]==c || genome[g.r]==c) return false;
    RunEvidence hist(code(c));
    Fragments used;
    int nonRun=0,flank=0,large=0;
    for(auto t:active) {
        if(t->start>=g.l || t->end<=g.r) continue;
        int a=t->index(g.l-1),b=t->index(g.r);
        if(a<0 || b<=a || used.seen(t)) continue;
        int n=b-a-1;
        if(n>=NLEN) {large++;continue;}
        int bad=0;
        for(int j=a+1;j<b;j++) bad+=t->seq[j]!=c;
        if(bad) {nonRun++;continue;}
        bool diff=t->seq[a]!=genome[g.l-1] || t->seq[b]!=genome[g.r];
        if(diff) {flank++;continue;}
        double w=t->weight();
        if(min(a-t->first,t->last-b)<12) w*=.5;
        hist.add(*t,tag(g.l,t),n,w);
    }
    if(large>=2 || nonRun+flank>max(2.,hist.all.total*.34)) return false;
    if(hist.all.total<4) return true;
    double score;
    auto [a,b]=hist.decide(k,score);
    if(debug) fprintf(stderr,"P %d %d %.1f %.1f %d %d %.3f\n",g.l,k,hist.all.total,hist.bins[k].total,a,b,score);
    if(a!=k || b!=k) {
        string lead(1,genome[g.l-1]);
        emit(g.l-1,lead+string(k,c),lead+string(a,c),lead+string(b,c),score+3.);
        for(int i=g.l-1;i<g.r;++i) masked[i-lo]=1;
    }
    return true;
}
struct Group {
    Stats stats;
    Split phase;
    vector<Slice> rows;
    double depth() const {return stats.total;}
    void add(Slice row,int tag) {
        stats.add(*row.t,row.weight);
        phase.add(tag,row.weight);
        rows.push_back(row);
    }
    string sequence(string_view reference,int hap=0,const signed char *labels=nullptr,const Read *start=nullptr) const {
        if(rows.empty()) return string(reference);
        int n=rows.front().b-rows.front().a;
        string seq;
        seq.reserve(n);
        for(int i=0;i<n;i++) {
            double votes[4]{};
            for(auto &s:rows) {
                int x=s.a+i;
                if(s.t->seq[x]=='N') continue;
                double w=s.weight*(s.t->q[x]>=12?1:s.t->q[x]>=7?.72:.4);
                if(hap && labels) {
                    int h=labels[s.t-start];
                    if(h!=hap) w*=h==0?.4:.02;
                }
                votes[code(s.t->seq[x])]+=w;
            }
            if(n==(int)reference.size()) votes[code(reference[i])]+=.95;
            seq+=bases[max_element(votes,votes+4)-votes];
        }
        return seq;
    }
};
void Tile::indel(const Locus &g,const vector<const Read*> &active) {
    if(homopolymer(g,active)) return;
    int l=g.l-1,r=g.r+1;
    string_view reference(genome.data()+l,r-l);
    map<int,Group> bySize;
    Fragments used;
    double dp=0;
    for(auto t:active) {
        if(t->start>l || t->end<r) continue;
        int a=t->index(l),b=t->index(r-1);
        if(a<0 || b<a || b-a>r-l+MAXGAP || used.seen(t)) continue;
        double w=t->weight();
        if(min(a-t->first,t->last-b)<12) w*=.55;
        bySize[b+1-a].add({t,a,b+1,w},tag(l,t));
        dp+=w;
    }
    if(dp<4) return;
    Group &refgroup=bySize[r-l];
    vector<pair<int,Group*>> sorted;
    for(auto &[n,item]:bySize) sorted.emplace_back(n,&item);
    sort(sorted.begin(),sorted.end(),[](auto &a,auto &b){return a.second->depth()>b.second->depth();});
    if(sorted.size()<2) return;
    auto [x,major]=sorted[0];
    auto [y,minor]=sorted[1];
    double u=major->depth(),v=minor->depth(),link=major->phase.evidence(minor->phase);
    bool linked=link>=3.0,noisy=platform==ONT;
    bool majorRef=major==&refgroup,minorRef=minor==&refgroup;
    Group &alt=majorRef?*minor:*major;
    if(alt.depth()<max(2.5,dp*(linked?.14:noisy?.225:.17)) || (alt.stats.good<1.8 && alt.depth()<6)) return;
    if(u<max(2.6,dp*.24)) return;
    double strand=bias(major->stats,minor->stats);
    if(!linked && majorRef && (strand>6 || (alt.stats.stranded() && v<9 && u>=6))) return;
    int d=abs(x-y),size=r-l-2;
    double err=noisy?(d==1?.025:d==2?.009:.003):(d==1?.005:.001);
    if(size>=10) err=max(err,noisy?(d<=2?.05:.015):.008);
    if(size>=22) err=max(err,noisy?(d<=2?.08:.03):.016);
    double score=logratio(v,u,err)+clamp(link,-7.,10.)-(linked?0.:max(0.,strand-1)*1.4);
    double cutoff=majorRef?(noisy?8.:6.):minorRef?-.35:1.85;
    bool het=score>cutoff && v>=2.25 && (linked || v>u*(noisy?.25:.17));
    if(majorRef && !het) return;
    string a=major->sequence(reference),b=het?minor->sequence(reference):a;
    if(!het && u>=10 && major->phase.n()>.65*u) {
        // An adjacent substitution can segregate on top of a fixed gap.
        auto *labels=phase.tags.data()+((l-lo)/CHUNK)*phase.stride;
        if(min(major->phase.left,major->phase.right)>=4) {
            auto s=major->sequence(reference,-1,labels,reads.data());
            auto t=major->sequence(reference,1,labels,reads.data());
            if(s!=t) {a=move(s);b=move(t);}
        }
    }
    if(debug) fprintf(stderr,"L %d %d %s %s %.2f %.2f %.2f %.2f\n",g.l,g.r,a.c_str(),b.c_str(),u,v,link,score);
    for(int i=l;i<r;++i) masked[i-lo]=1;
    localCall(l,string(reference),a,b,max(1.,majorRef?score:3*u));
}
