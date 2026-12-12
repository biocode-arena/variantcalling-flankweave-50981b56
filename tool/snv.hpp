// Collapse overlapping mates and redundant alignments at a locus. The first
// four bytes of the opaque name are a key, remaining bytes disambiguate hits.
struct Fragments {
    const Byte *keys[64]{};
    bool seen(const Read *r) {
        int h=(i32(r->name)*2654435761u)>>26;
        for(int z=0;z<4;z++,h=(h+1)&63) {
            if(!keys[h]) {keys[h]=r->name;return false;}
            if(!memcmp(keys[h],r->name,16)) return true;
        }
        return false;
    }
};
void Tile::snp(int p,const vector<const Read*> &active) {
    Stats count[4];
    Split split[4];
    double clean[4]{}, mq[4]{};
    int rc=code(genome[p]);
    Fragments used;
    for(auto r:active) {
        if(p<r->start || p>=r->end) continue;
        int j=r->index(p);
        if(j<0 || r->seq[j]=='N') continue;
        int q=r->q[j]; if(q==255) q=25;
        if(q<4 || used.seen(r)) continue;
        double w=r->weight();
        int edge=min(j-r->first,r->last-1-j);
        bool clip=(r->first>4 && j-r->first<7)||(r->size-r->last>4 && r->last-j<=7);
        if(edge<3) w*=.78;
        if(clip) w*=.16;
        int allele=code(r->seq[j]);
        if(platform==SHORT) {
            int low=0;
            for(int i=max(0,j-9);i<min(j+10,r->size);i++) low+=r->q[i]<20;
            if(low>=3) w*=max(.3,1.0-.12*(low-2));
            if(r->first+r->size-r->last>25) w*=.58;
            w*=q>=25?1:q>=15?.8:q>=10?.45:.05;
            if(q>=25 && low<=2 && !clip && r->burden<=5 && edge>=1)
                clean[allele]+=w;
        } else {
            if(edge<20) w*=.55;
            w*=q>=12?1:q>=8?.85:q>=6?.58:.3;
            if(q>=12) clean[allele]+=w;
        }
        if(platform!=SHORT) split[allele].add(tag(p,r),w);
        mq[allele]+=min(60,r->mq)*w;
        count[allele].add(*r,w,q);
    }
    int x=-1,y=-1;
    for(int i=0;i<4;++i) if(i!=rc) {
        if(x<0 || count[i].total>count[x].total) {y=x;x=i;}
        else if(y<0 || count[i].total>count[y].total) y=i;
    }
    Stats &a=count[x],&b=count[y],&r=count[rc];
    double u=a.total,v=r.total;
    double err=platform==ONT?.035:platform==HIFI?.004:.00025;
    double score=logratio(u,v,err);
    if(debug) fprintf(stderr,"S %d %c>%c %.2f %.2f %.1f mq%.1f q%.1f f%.1f %.1f %.2f %.2f %.1f %.1f\n",p+1,genome[p],bases[x],u,v,b.total,a.good,a.meanq(),a.fwd,score,clean[x],clean[rc],mq[x]/max(.1,u),mq[rc]/max(.1,v));
    if(a.n<2 || u<1.2) {
        if(!shallow || a.n!=1 || u<.99 || clean[x]<.99 || a.meanq()<35 || mq[x]<50 ||
           v<.85 || mq[rc]<v*40 || b.total>.2) return;
        bool cpg=(genome[p]=='C' && bases[x]=='T' && p+1<nref && genome[p+1]=='G') ||
                 (genome[p]=='G' && bases[x]=='A' && p && genome[p-1]=='C');
        if(cpg && v<=6.3) {
            emit(p,string(1,genome[p]),string(1,bases[x]),string(1,genome[p]),1.);
        }
        return;
    }
    int second=rc;
    if(platform==SHORT) {
        double aq=mq[x]/u,rq=mq[rc]/max(.01,v);
        // At low coverage, two high quality independent observations can be
        // sufficient. Low complexity miscalls usually have poor flanking bases.
        double cutoff=6.1+(a.stranded()?1:0)+(a.meanq()<29?1.:0.)+
                      (aq<30?1:0)+(clean[x]+.25<u?1.8:0);
        if(score<cutoff || u<.143*(u+v) || (a.good<.6 && (u<2.4 || aq<1.))) return;
        if(a.meanq()<26 && u<max(5.,.32*(u+v)) && clean[x]<1.5) return;
        if(u<3 && a.meanq()<28 && clean[x]<1.25 && a.n>2) return;
        if(a.stranded() && (a.meanq()<28 || (u>=5 && v>2*u) || (u>=7 && v>=5 && clean[x]<.75*u))) return;
        if(clean[x]<.5 && u<max(3.2,.39*(u+v))) return;
        if(aq+20<rq && u<.315*(u+v) && aq<32) return;
        if(b.total>=max(1.65,u*.22) && b.total>v*2.5 && clean[y]>.6) second=y;
        else {
            double re=.002;
            if(v>1.3) re=.004;
            if(v>=3 && min(aq,rq)<50) re=.016;
            if(rq+12<aq || aq<20) re=max(re,.016);
            if(logratio(v,u,re)<-.35 || (v<.16*(u+v) && u+v>23)) second=x;
        }
    } else {
        double link=split[x].evidence(split[rc]);
        double bonus=clamp(link,-4.,10.);
        double strand=bias(a,r);
        bool noisy=platform==ONT;
        bool linked=link>=3.0;
        double frac=u/(u+v);
        if((a.good<1 && u<5) || (u<2.6 && !linked)) return;
        double penalty=noisy?max(0.,strand-1.2)*1.8:0.;
        if(noisy && a.meanq()<12) penalty+=(12-a.meanq())*1.8;
        if(noisy && a.meanq()<9 && !linked && frac<.66) return;
        double threshold=noisy?(linked?.165:.275):(linked?.125:.185);
        if(frac<threshold || score+bonus-penalty<(noisy?8:7)) return;
        if(!linked && (strand>7.5 || (a.stranded() && v>2*u && u>=4))) return;
        if(noisy && !linked && (strand>6.0 || (a.stranded() && u<11))) return;
        if(noisy && !linked && clean[x]<u*.25 && frac<.57) return;
        if(b.total>=max(2.5,u*.26) && b.total>v*2.7 && (!noisy || !b.stranded())) second=y;
        else {
            double het=logratio(v,u,noisy?.018:.004)+bonus;
            if(het<-.25 || (!linked && v<(noisy?.203:.135)*(u+v))) second=x;
        }
    }
    emit(p,string(1,genome[p]),string(1,bases[x]),string(1,bases[second]),score);
}
