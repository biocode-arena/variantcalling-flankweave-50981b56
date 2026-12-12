#include "bam.hpp"
#include <cmath>
#include <map>
#include <set>
#include <chrono>
#include <deque>
#include <tuple>
#include <cstdlib>
using Clock=chrono::steady_clock;
const bool debug=getenv("FLANK_DEBUG")!=nullptr;
constexpr int PAD=360, MAXGAP=75;
struct Call {
    int pos;
    string r,a,gt;
    double score;
    bool operator<(const Call &b) const {return tie(pos,r,a)<tie(b.pos,b.r,b.a);}
};
constexpr auto unpack=[]() {
    array<array<char,2>,256> pairs{};
    const char *dict="NACNGNNNTNNNNNNN";
    for(int i=0;i<256;i++) pairs[i]={dict[i>>4],dict[i&15]};
    return pairs;
}();
struct Match {int start,end,q;};
struct Read {
    int start,end,first,last,mq,flag,size;
    const Byte *q;
    const Byte *name;
    string seq;
    vector<Match> match;
    int burden=0;
    bool rev() const {return flag&16;}
    int index(int p) const {
        if(match.size()==1) return p-start+first;
        auto it=lower_bound(match.begin(),match.end(),p,[](const Match &m,int x){return m.end<=x;});
        if(it==match.end() || p<it->start) return -1;
        return it->q+p-it->start;
    }
    double weight() const {
        double w=mq>=25?1:mq>=10?.90:mq>=4?.70:mq>0?.48:.15;
        if(platform==SHORT) {
            if((flag&3)!=3) w*=.75;
            if(burden>5) w*=max(.4,1.-.09*(burden-5));
        }
        return w;
    }
};
struct Column {
    uint16_t cnt[4]{};
    int depth() const {return cnt[0]+cnt[1]+cnt[2]+cnt[3];}
};
struct Event {
    int l,r,d; // reference span of all equivalent placements, length change
    bool clipped;
    bool operator<(const Event &b) const {return tie(l,r,d)<tie(b.l,b.r,b.d);}
};
struct Locus {int l,r,n;};
struct Stats {
    double total=0,fwd=0,good=0,qual=0;
    int n=0,mapped=0;
    void add(const Read &r,double w,int bq=30) {
        ++n; mapped+=r.mq>0; total+=w; fwd+=r.rev()?0:w; good+=r.mq>=15?w:0; qual+=w*bq;
    }
    double reverse() const {return total-fwd;}
    double meanq() const {return qual/max(.01,total);}
    bool stranded() const {return min(fwd,reverse())<.3;}
};
inline double logratio(double a,double b,double err) {
    return a*log(.5/err)+b*log(.5/(1.-err));
}
#include "phase.hpp"
#include "runs.hpp"
struct Tile {
    PhaseTable phase;
    int tag(int p,const Read *rd) const {return phase.get(p,rd-reads.data());}
    int low,high,lo,hi;
    vector<Read> reads;
    vector<Column> pile;
    vector<Event> gaps;
    vector<Call> calls;
    vector<char> masked;
    bool shallow=false;
    Tile(int a,int b):low(a), high(b), lo(max(0,a-PAD)),hi(min(nref,b+PAD)),pile(hi-lo),masked(hi-lo) {}
    void gap(int p,int d,const char *ins,bool clipped=false) {
        int l=p,e=p+max(0,-d),r=e;
        if(e>nref || p<0) return;
        if(d<0) {
            while(l>0 && p-l<150 && genome[l-1]==genome[l-1-d]) --l;
            while(r<nref && r-e<150 && genome[r]==genome[r+d]) ++r;
        } else {
            for(int i=d-1;l>0 && p-l<150 && genome[l-1]==ins[i];i=i?i-1:d-1) --l;
            for(int i=0;r<nref && r-e<150 && genome[r]==ins[i];i=i==d-1?0:i+1) ++r;
        }
        gaps.push_back({l,r,d,clipped});
    }
    void clipSeed(const Read&,bool);
    void add(Raw b) {
        int s=b.start(),len=b.len(),nc=b.nc();
        if(!nc || len<15) return;
        const Byte *cg=b.cigar();
        if(nc==2 && (cg[0]&15)==4 && (cg[4]&15)==3) cg=b.longCigar(nc);
        Read &t=reads.emplace_back();
        t.size=len;t.name=b.p+32;t.mq=b.mq();t.flag=b.flag();t.q=b.qualities();
        t.seq.resize(len);
        const Byte *packed=b.packed();
        for(int i=0;i<len/2;i++) memcpy(t.seq.data()+i*2,unpack[packed[i]].data(),2);
        if(len&1) t.seq.back()=unpack[packed[len/2]][0];
        t.match.reserve(nc/2+1);
        int p=s,q=0;
        for(int k=0;k<nc;k++) {
            U32 word=i32(cg+4*k);
            int op=word&15,n=word>>4;
            if(op==0 || op==7 || op==8) {
                t.match.push_back({p,p+n,q});
                int a=max(0,lo-p),z=min(n,hi-p);
                if(z>a) {
                    auto *seq=t.seq.data()+q;
                    auto *quality=t.q+q;
                    for(int j=a;j<z;++j) {
                        char c=seq[j];
                        if(c=='N'||quality[j]<(platform==SHORT?10:platform==ONT?5:4)) continue;
                        if(c!=genome[p+j]) ++t.burden;
                        ++pile[p+j-lo].cnt[code(c)];
                    }
                }
                p+=n;q+=n;
            } else if(op==1 || op==2) {
                if(n<=MAXGAP && p>=lo && p<hi && k>0 && k<nc-1)
                    gap(p,op==1?n:-n,t.seq.data()+q);
                if(op==1) q+=n;
                else p+=n;
            } else if(op==3) p+=n;
            else if(op==4) q+=n;
        }
        if(t.match.empty()) {reads.pop_back();return;}
        t.start=t.match.front().start;t.end=t.match.back().end;
        t.first=t.match.front().q;
        auto &m=t.match.back();t.last=m.q+m.end-m.start;
        if(platform==SHORT && t.mq>=5 && t.last-t.first>=42) {
            if(t.first>=14) clipSeed(t,true);
            if(len-t.last>=14) clipSeed(t,false);
        }
    }
    void extend(int &l,int &r);
    vector<Locus> regions() {
        sort(gaps.begin(),gaps.end());
        vector<Locus> reg,seeds;
        for(size_t i=0,j;i<gaps.size();i=j) {
            auto [l,r,d,clipped]=gaps[i];
            for(j=i+1;j<gaps.size() && gaps[j].l==l && gaps[j].r==r && gaps[j].d==d;++j) {}
            int n=j-i;
            if(l<lo+5 || r>=hi-5 || r-l>165) continue;
            int dp=pile[l-1-lo].depth();
            int need=platform==ONT?max(4,dp/7):platform==HIFI?max(3,dp/10):(dp<=18?1:max(2,dp/22));
            if(n<need || (clipped && n==1)) continue;
            if(platform==SHORT) extend(l,r);
            seeds.push_back({l,r,n});
        }
        // Extending a repeated tract can reverse the order of two left edges.
        if(platform==SHORT) sort(seeds.begin(),seeds.end(),[](auto &a,auto &b){return a.l<b.l;});
        int margin=platform==SHORT?3:1;
        for(auto &g:seeds) {
            if(reg.empty() || reg.back().r+margin<g.l) {
                reg.push_back(g);
            } else if(g.r-reg.back().l<=170) {
                reg.back().r=max(g.r,reg.back().r);
                reg.back().n+=g.n;
            } else if(g.n>reg.back().n) {
                reg.back()=g;
            }
        }
        return reg;
    }
    void emit(int pos,string r,string a,string b,double score) {
        if(r==a && r==b) return;
        if(r==a) swap(a,b);
        while(r.size()>1 && a.size()>1 && b.size()>1 && r.back()==a.back() && r.back()==b.back()) {
            r.pop_back();a.pop_back();b.pop_back();
        }
        size_t k=0;
        while(k+1<min({r.size(),a.size(),b.size()}) && r[k]==a[k] && r[k]==b[k]) ++k;
        pos+=k;
        r.erase(0,k);a.erase(0,k);b.erase(0,k);
        if(pos<low || pos>=high || a.find_first_not_of("ACGT")!=string::npos ||
           b.find_first_not_of("ACGT")!=string::npos || r.find_first_not_of("ACGT")!=string::npos) return;
        if(max({r.size(),a.size(),b.size()})-min({r.size(),a.size(),b.size()})>MAXGAP) return;
        string gt="0/1";
        if(b==a) gt="1/1";
        else if(b!=r) {gt="1/2"; a+=","+b;}
        calls.push_back({pos,r,a,gt,score});
    }
    void localCall(int,const string&,const string&,const string&,double);
    void indel(const Locus &g,const vector<const Read*> &active);
    bool homopolymer(const Locus&,const vector<const Read*>&);
    void shortIndel(const Locus&,const vector<const Read*>&);
    void snp(int p,const vector<const Read*> &active);
    void run(const vector<Raw>& raw) {
        reads.reserve(raw.size());
        if(platform==SHORT) for(auto b:raw) add(b);
        if(reads.empty()) return;
        if(platform==SHORT) {
            int highDepth=0,covered=0;
            for(int p=low;p<high;p+=32) {
                int d=pile[p-lo].depth();
                highDepth+=d>=18;
                covered+=d>0;
            }
            shallow=covered>25 && highDepth*3<covered;
        }
        if(platform!=SHORT) phase.build(lo,hi,reads,pile);
        auto loci=regions();
        vector<const Read*> active;
        size_t j=0;
        auto seek=[&](int p) {
            active.erase(remove_if(active.begin(),active.end(),[&](auto t){return t->end<p-25;}),active.end());
            while(j<reads.size() && reads[j].start<=p+25) {
                if(reads[j].end>=p-25) active.push_back(&reads[j]);
                ++j;
            }
        };
        for(auto &g:loci) {seek(g.l);if(platform==SHORT) shortIndel(g,active);else indel(g,active);}
        j=0;active.clear();
        for(int p=low;p<high;++p) {
            auto &c=pile[p-lo];
            int rc=code(genome[p]),depth=c.depth(),alt=depth-c.cnt[rc];
            if(!alt || (alt==1 && (!shallow || depth>8)) || alt*9<depth || masked[p-lo] || genome[p]=='N') continue;
            seek(p);snp(p,active);
        }
    }
};
#include "normalize.hpp"
#include "snv.hpp"
#include "local.hpp"
#include "long.hpp"
#include "driver.hpp"
