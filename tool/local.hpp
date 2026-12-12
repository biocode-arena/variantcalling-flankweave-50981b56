// A displacement can end inside a second tandem tract, particularly at
// interruptions in a repeated motif. Try to reach a stable flank on each side.
void Tile::extend(int &l,int &r) {
    int first=l,last=r;
    if(r-l>80 || l<lo+96 || r>=hi-96) return;
    for(int step=1;step<=6;step++) {
        int p=l+1,q=r-2;
        while(p>l-72 && genome[p]==genome[p-step]) --p;
        while(q<r+72 && genome[q]==genome[q+step]) ++q;
        int a=p-step+1,b=q+step;
        if(l-a>=max(10,3*step)) first=min(first,a);
        if(b-r>=max(10,3*step)) last=max(last,b);
    }
    if(last-first<85) {l=first;r=last;}
}
// The free end of a soft clip sometimes reaches the other side of an
// insertion or deletion. Look for the distal flank and infer the displacement.
void Tile::clipSeed(const Read &t,bool left) {
    int p=left?t.start:t.end;
    int clip=left?t.first:t.size-t.last;
    if(p<lo+MAXGAP+clip || p>=hi-MAXGAP-clip) return;
    int len=min(clip,20);
    const char *seq=t.seq.data()+(left?0:t.size-len);
    int target=left?p-clip:p+clip-len;
    int best=0,qual=len>=17?2:1;
    for(int dist=0;dist<=MAXGAP;dist++) {
        for(int d:{dist,-dist}) {
            if(d>clip-len+5) continue;
            int o=target+(left?d:-d);
            int bad=0;
            for(int j=0;j<len && bad<=qual;j++) bad+=genome[o+j]!=seq[j];
            if(bad<=qual) {
                if(d==0) return;
                qual=bad-1;best=d;
            }
        }
        if(qual<0) break;
    }
    if(!best) return;
    if(left) {
        if(best>0 && best<=clip) gap(p,best,t.seq.data()+t.first-best,true);
        if(best<0) gap(p+best,best,nullptr,true);
    } else {
        if(best>0 && best<=clip) gap(p,best,t.seq.data()+t.last,true);
        if(best<0) gap(p,best,nullptr,true);
    }
}
struct Slice {
    const Read *t;
    int a,b;
    double weight;
    string_view seq() const {return string_view(t->seq).substr(a,b-a);}
};
// Find the most consistent projection of an interval boundary. A direct BAM
// projection is preferred unless it falls in a gap or the flank aligns poorly.
static int anchor(const Read &t,int p,bool left,int offset,int guess) {
    int best=-1;
    double score=7;
    for(int i=max(0,guess-MAXGAP);i<=min(t.size,guess+MAXGAP);++i) {
        if(left ? i>=offset : i<=offset) continue;
        int len=min(16,left?i:t.size-i);
        if(len<8) continue;
        int j=left?i-len:i,k=left?p-len:p;
        int bad=0;
        for(int h=0;h<len && bad<=2;h++) bad+=genome[k+h]!=t.seq[j+h];
        if(bad>2) continue;
        double value=len-4*bad-.025*abs(i-guess);
        if(value>score) {score=value;best=i;}
    }
    return best;
}
static bool project(const Read &t,int l,int r,Slice &out) {
    int a=(l>=t.start && l<t.end)?t.index(l):-1;
    int b=(r>t.start && r<=t.end)?t.index(r-1):-1;
    if(a<0 && b<0) return false;
    if(b>=0) ++b;
    bool left=a<0 || (a<t.first+5 && t.first>=6);
    bool right=b<0 || (b>t.last-5 && t.last<t.size-6);
    if(left && right) return false;
    if((left && t.first<6) || (right && t.size-t.last<6)) return false;
    if(left || right) {
        if(left) a=anchor(t,l,true,b,b-(r-l));
        else b=anchor(t,r,false,a,a+r-l);
        if(a<0 || b<0) return false;
    }
    if(b-a<1 || b-a>r-l+MAXGAP) return false;
    double w=t.weight();
    if(left||right) w*=.92;
    int edge=min(a,t.size-b);
    if(edge<2) w*=.8;
    if(edge<8 && (t.first+t.size-t.last)>15 && !(left||right)) w*=.6;
    if(b-a!=r-l && t.burden>2) w*=.88;
    if(t.seq.find('N',a)<size_t(b)) return false;
    out={&t,a,b,w};return true;
}
struct Hap {
    string seq;
    Stats support;
    double conf=0;
    double n() const {return support.total;}
};
static int hamming(string_view a,string_view b) {
    int count=0;
    for(size_t k=0;k<a.size();k++) count+=a[k]!=b[k];
    return count;
}
// Evaluate the very common case in which a read with a substitution at its
// end is actually a partial match to the consensus insertion or deletion.
static bool fitsEdge(const Slice &s,string_view hap,int l,int r) {
    int m=s.t->size, k=hap.size(),delta=k-(s.b-s.a);
    int a=s.a,b=s.b;
    bool left=a<m-b;
    if(min(a,m-b)>22 && a>=s.t->first+9 && b<=s.t->last-9) return false;
    if(left) a-=delta;
    else b+=delta;
    int x=left?max(0,a-14):a,y=left?b:min(m,b+14);
    for(int j=max(0,x);j<min(m,y);j++) {
        char c=j<a?genome[l+j-a]:j>=b?genome[r+j-b]:hap[j-a];
        if(s.t->seq[j]!=c && s.t->q[j]>=18) return false;
    }
    return true;
}
static int extraBases(string_view a,string_view b) {
    if(a.size()>b.size()) swap(a,b);
    int n=a.size(),i=0,j=0;
    while(i<n && a[i]==b[i]) ++i;
    while(j<n-i && a[n-1-j]==b[b.size()-1-j]) ++j;
    return n-i-j;
}
static vector<Hap> consensus(vector<Slice> &slices,const string &reference,int l,int r) {
    map<string_view,double> freq;
    for(auto &s:slices) freq[s.seq()]+=s.weight;
    freq[reference];
    vector<Hap> c;
    for(auto &[seq,n]:freq) {
        double value=n;
        if(seq==reference) value+=.25;
        else if(!extraBases(seq,reference)) value+=.17;
        c.push_back({string(seq),{},value});
    }
    sort(c.begin(),c.end(),[](auto &a,auto &b){return a.conf>b.conf;});
    vector<Hap> h;
    // Preserve a second sequence of the same length only when it has
    // independent exact support (e.g. a SNP in phase with an insertion).
    for(auto &item:c) {
        bool keep=true;
        for(auto &k:h) if(k.seq.size()==item.seq.size() && item.seq!=reference &&
            (item.conf<1.75 || item.conf<.20*k.conf)) keep=false;
        if(keep) h.push_back(item);
        if(h.size()>=12) break;
    }
    if(h.empty()) return h;
    for(auto &k:h) k.conf=0;
    Fragments used;
    for(auto &s:slices) {
        string_view allele=s.seq();
        int best=-1,dist=10000;
        for(int i=0;i<(int)h.size();i++) if(h[i].seq.size()==allele.size()) {
            int v=hamming(allele,h[i].seq);
            if(v<dist) {best=i;dist=v;}
        }
        if(best<0 || dist>max(3,int(allele.size()/6))) continue;
        if(best!=0 && !h[0].seq.empty() && fitsEdge(s,h[0].seq,l,r)) continue;
        if(used.seen(s.t)) continue;
        double w=s.weight*(dist?max(.4,1.-.18*dist):1.);
        Hap &u=h[best];
        u.support.add(*s.t,w);
        if(!dist && s.t->burden<=4 && s.t->mq>=10 && s.a>2 && s.b<s.t->size-2)
            u.conf+=w;
    }
    sort(h.begin(),h.end(),[](auto &a,auto &b){return a.n()>b.n() || (a.n()==b.n() && a.conf>b.conf);});
    return h;
}
// Approximate the per-fragment probability of a length error from the
// difference between two alleles, and the number of identical placements.
static double slip(const string &a,const string &b) {
    int d=abs(int(a.size())-int(b.size()));
    if(!d) return .003;
    const string &longer=a.size()>b.size()?a:b;
    const string &shorter=a.size()>b.size()?b:a;
    int n=shorter.size(),left=0,right=0;
    while(left<n && longer[left]==shorter[left]) left++;
    while(right<n && longer[n+d-right-1]==shorter[n-right-1]) right++;
    int span=left+right-n;
    if(span<0) return .001;
    if(d==1) return span<6?.00045:span<10?.001:span<14?.003:span<18?.009:span<22?.021:span<26?.045:.095;
    if(d>=2 && span>5) {
        int step=d;
        for(int j=1;j<d;j++) {
            if(d%j) continue;
            bool match=true;
            for(int k=j;k<d;k++) if(longer[left+k]!=longer[left+k-j]) match=false;
            if(match) {step=j;break;}
        }
        if(step<d) return span<20?.0003:span<35?.0015:.005;
        double repeats=double(span)/d;
        return repeats<5?.00025:repeats<9?.001:repeats<14?.003:repeats<20?.009:.02;
    }
    return .00015;
}
void Tile::shortIndel(const Locus &g,const vector<const Read*> &active) {
    int l=g.l-2,r=g.r+2;
    if(l<20 || r>=nref-20) return;
    string reference(genome.substr(l,r-l));
    vector<Slice> slices;
    bool changed=false;
    for(auto t:active) {
        if(t->end<=l || t->start>=r) continue;
        Slice s;
        if(!project(*t,l,r,s)) continue;
        slices.push_back(s);
        changed|=s.b-s.a!=r-l;
    }
    if(!changed || slices.empty()) return;
    auto h=consensus(slices,reference,l,r);
    if(h.size()<2) return;
    auto &a=h[0],&b=h[1];
    double u=a.n(),v=b.n();
    bool majorRef=a.seq==reference,minorRef=b.seq==reference;
    double err=slip(a.seq,b.seq);
    int len=r-l-4;
    double s=logratio(v,u,err);
    double threshold=majorRef?(len<4?7.:len<9?4.5:len<14?2.5:1.0):minorRef?-.45:2.;
    bool het=s>threshold && v>=.75 && v>=u*.105;
    if(v<1.55 && b.conf<.72 && (!minorRef || v<.88)) het=false;
    if(minorRef && u>=6.5 && v<=1.2 && len<21) het=false;
    if(!minorRef && !majorRef && (v<1.6 || v<.185*u)) het=false;
    if(majorRef && b.support.n<2 && (len<6 || u>5.2 || b.conf<.88)) het=false;
    int change=abs(int(a.seq.size())-int(b.seq.size()));
    bool simple=!extraBases(b.seq,reference);
    // In long repeats two distinct non-reference lengths often segregate.
    // One spanning, clean molecule can carry information at very low depth.
    bool regular=change && simple && !extraBases(a.seq,reference);
    if(!majorRef && !minorRef && regular && len>=9 && s>.6 &&
       v>=.84 && v>=.14*u && b.conf>=.83) het=true;
    if(majorRef && change>=2 && v>=.84 && u<=6 && b.conf>=.84 && s>=1.6 &&
       simple && (len>=4 || change>=4)) het=true;
    if(!shallow && majorRef && b.support.n<2 && len<48) het=false;
    if(debug) fprintf(stderr,"I %d %d %s %.2f %s %.2f %s %.2f %s %.2f %.2f %.2f %.2f %.5f %d\n",g.l,g.r,reference.c_str(),majorRef?u:minorRef?v:0.,a.seq.c_str(),u,b.seq.c_str(),v,h.size()>2?h[2].seq.c_str():"-",h.size()>2?h[2].n():0.,s,a.conf,b.conf,err,het);
    if(majorRef && !het) return;
    if(u<1.4 || a.support.n<2) {
        if(!het || !regular || min(u,v)<.85 || min(a.conf,b.conf)<.8 || len<8) return;
    }
    auto &alt=majorRef?b:a;
    if(alt.support.good<.5 && (alt.n()<3 || alt.support.mapped<2)) return;
    if(majorRef && b.support.mapped<2 && !shallow) return;
    if(majorRef && bias(a.support,b.support)>7.5 && v<u*.45) return;
    string second=het?b.seq:a.seq;
    if(a.seq.size()==reference.size() && second.size()==reference.size()) return;
    for(int i=l;i<r;++i) masked[i-lo]=1;
    localCall(l,reference,a.seq,second,max(1.,majorRef?s:3*u));
}
