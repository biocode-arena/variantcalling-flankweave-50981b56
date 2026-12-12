// Separate substitutions from an indel when a haplotype has a simple
// one-gap alignment. Keep complex or overlapping edits in one VCF record.
struct Edits {
    int gap=-1,size=0;
    string insert;
    vector<pair<int,char>> snps;
    bool align(string_view r,string_view a) {
        int diff=int(a.size())-int(r.size());
        int n=min(r.size(),a.size());
        if(!diff) {
            for(int i=0;i<n;i++) if(r[i]!=a[i]) snps.emplace_back(i,a[i]);
            return snps.size()<=2;
        }
        int best=2,start=-1;
        // Sweep the gap through both strings, updating prefix and suffix
        // mismatch costs in constant time. Resolve ties to the left.
        int rd=max(0,-diff),ad=max(0,diff);
        int before=0,after=0;
        for(int i=0;i<n;i++) after+=r[i+rd]!=a[i+ad];
        for(int i=0;i<=n;i++) {
            int mm=before+after;
            if(mm<best) {best=mm;start=i;}
            if(i<n) {
                before+=r[i]!=a[i];
                after-=r[i+rd]!=a[i+ad];
            }
        }
        if(start<1 || r[start-1]!=a[start-1]) return false;
        gap=start-1;size=rd;insert=a.substr(start,ad);
        for(int i=0;i<n;i++) {
            int x=i+(i>=start?rd:0),y=i+(i>=start?ad:0);
            if(r[x]!=a[y]) snps.emplace_back(x,a[y]);
        }
        return true;
    }
};
// A compound expansion or contraction of two independent tandem runs
// sometimes has no one-gap alignment. Only split it if both gaps can slide,
// there is an exact intervening anchor, and no substitutions are needed.
static int repeatPair(string_view a,string_view b) {
    if(a.size()>b.size()) swap(a,b);
    int d=b.size()-a.size(),n=a.size();
    if(d<2 || d>MAXGAP) return -1;
    int prefix=0,suffix=0;
    while(prefix<n && a[prefix]==b[prefix]) ++prefix;
    while(suffix<n && a[n-1-suffix]==b[n+d-1-suffix]) ++suffix;
    if(prefix+suffix>=n || prefix<3 || suffix<3) return -1;
    for(int delta=1;delta<d;++delta) {
        int l=prefix,r=n-suffix;
        while(l && a[l-1]==b[l-1+delta]) --l;
        while(r<n && a[r]==b[r+delta]) ++r;
        if(prefix-l<2 || r-(n-suffix)<2 || l==0) continue;
        int mid=prefix;
        while(mid<n-suffix && a[mid]==b[mid+delta]) ++mid;
        if(mid==n-suffix) return delta;
    }
    return -1;
}
void Tile::localCall(int p,const string &r,const string &a,const string &b,double score) {
    Edits x,y;
    if(!x.align(r,a) || !y.align(r,b)) {
        bool fixed=a==b;
        const auto &alt=r==a?b:a;
        int d=(fixed || a==r || b==r)?repeatPair(r,alt):-1;
        if(d>0) {
            int mid=0;
            while(r[mid]==alt[mid]) ++mid;
            int u=mid+(r.size()>alt.size()?d:0);
            int v=mid+(r.size()<alt.size()?d:0);
            emit(p,r.substr(0,u),alt.substr(0,v),fixed?alt.substr(0,v):r.substr(0,u),score);
            emit(p+u,r.substr(u),alt.substr(v),fixed?alt.substr(v):r.substr(u),score);
        } else emit(p,r,a,b,score);
        return;
    }
    if((x.gap>=0 && y.gap>=0 && x.gap!=y.gap) || (x.snps.empty() && y.snps.empty())) {
        emit(p,r,a,b,score);return;
    }
    int gap=max(x.gap,y.gap),len=max(x.size,y.size);
    map<int,pair<char,char>> sub;
    for(auto [q,c]:x.snps) sub[q].first=c;
    for(auto [q,c]:y.snps) sub[q].second=c;
    if(gap<0 || sub.size()>2) {emit(p,r,a,b,score);return;}
    for(auto &entry:sub) if(entry.first>=gap && entry.first<=gap+len) {
        emit(p,r,a,b,score);return;
    }
    auto part=[&](const Edits &e) {
        return r.substr(gap,1)+e.insert+r.substr(gap+1+e.size,len-e.size);
    };
    emit(p+gap,r.substr(gap,len+1),part(x),part(y),score);
    for(auto [q,alleles]:sub) {
        auto [u,v]=alleles;
        emit(p+q,r.substr(q,1),string(1,u?u:r[q]),string(1,v?v:r[q]),score);
    }
}
