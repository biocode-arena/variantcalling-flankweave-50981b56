// Distribute one ordered range of records over padded genomic tiles.
struct Part {
    int first=-1,finish=-1;
    vector<vector<Raw>> buckets;
    const Byte *parse(const Byte *p,const Byte *end,int width) {
        while(end-p>=4) {
            int length=i32(p);
            if(length<32) return nullptr;
            if(length>end-p-4) break;
            Raw read{p+4}; p+=4+length;
            if(i32(read.p)!=chr || read.start()<0 || read.start()>=nref ||
                (read.flag()&(4|256|512|1024))) continue;
            if((read.flag()&2048) && (platform==SHORT || read.mq()<10)) continue;
            if(read.mq()==0 && platform!=SHORT) continue;
            int pos=read.start();
            int bottom=max(0,pos-PAD)/width;
            if(32+read.p[8]+4*read.nc()>length) return nullptr;
            int span=read.span();
            if(span<=0 || (platform==SHORT && span>5000) || ((read.flag()&2048) && span<500)) continue;
            int top=min(nref-1,pos+span+PAD)/width;
            if(first<0) first=bottom;
            if(bottom<finish) return nullptr;
            if(top-first>=(int)buckets.size()) buckets.resize(top-first+1);
            for(int t=bottom;t<=top;t++) buckets[t-first].push_back(read);
            finish=bottom;
        }
        return p;
    }
};
static const Byte *partitionReads(const Buffer &data,const Byte *p,int width,
                                vector<vector<Raw>> &bins,int &last,int &finish) {
    vector<const Byte*> cuts{p};
    if(platform==SHORT && omp_get_max_threads()>1) for(unsigned i:data.seams) {
        const Byte *b=data.buf.get()+i;
        if(b>p && data.end-b>=53 && i32(b+4)==chr && b[12]==17 && b[52]==0)
            cuts.push_back(b);
    }
    int n=cuts.size(),bad=0;
    cuts.push_back(data.end);
    vector<Part> parts(n);
    const Byte *tail=nullptr;
    #pragma omp parallel for if(n>1) reduction(+:bad)
    for(int i=0;i<n;++i) {
        const Byte *end=parts[i].parse(cuts[i],cuts[i+1],width);
        if(i==n-1) tail=end;
        else if(end!=cuts[i+1]) bad++;
    }
    // Records can straddle members. Fall back to the continuous stream if
    // any candidate split was not reachable from the previous one.
    if(bad || !tail) {
        parts.clear();parts.resize(1);
        tail=parts[0].parse(p,data.end,width);
        if(!tail) throw runtime_error("Invalid or unsorted BAM");
    }
    for(auto &part:parts) if(part.first>=0) {
        finish=part.finish;
        last=max(last,part.first+int(part.buckets.size())-1);
        for(int t=0;t<(int)part.buckets.size();t++) {
            auto &dest=bins[part.first+t],&src=part.buckets[t];
            if(dest.empty()) dest.swap(src);
            else dest.insert(dest.end(),src.begin(),src.end());
        }
    }
    return tail;
}
static void process(const char *bam,const char *fasta,const char *vcf,int threads) {
    threads=max(1,threads);
    omp_set_dynamic(0); omp_set_num_threads(threads);
    auto start=Clock::now();
    auto now=[&](){return chrono::duration<double>(Clock::now()-start).count();};
    readReference(fasta);
    double tRef=now(),tDecode=0,tSort=0,tCall=0;
    Reader f(bam);
    vector<Call> result;
    int width=0,first=0;
    vector<vector<Raw>> bins;
    deque<pair<int,Buffer>> buffers;
    const Byte *tail=nullptr; size_t carry=0;
    while(!f.done()) {
        double a=now();
        Buffer block=f.batch(tail,carry);
        double b=now(); tDecode+=b-a;
        const Byte *p=block.buf.get();
        if(!width) {
            p=header(p);
            width=platform==SHORT?32768:131072;
            bins.resize((nref+width-1)/width);
        }
        int last=first-1,finish=first;
        p=partitionReads(block,p,width,bins,last,finish);
        carry=block.end-p; tail=p;
        if(f.done()) {
            if(carry) throw runtime_error("Truncated BAM");
            finish=bins.size();
        }
        buffers.emplace_back(last,move(block));
        double c=now();tSort+=c-b;
        vector<unique_ptr<Tile>> loaded(finish-first);
        if(platform!=SHORT) {
            vector<RunData> stats(threads);
            #pragma omp parallel for schedule(dynamic,1)
            for(int k=first;k<finish;k++) {
                if(bins[k].empty()) continue;
                auto t=make_unique<Tile>(k*width,min(nref,(k+1)*width));
                t->reads.reserve(bins[k].size());
                for(auto rd:bins[k]) t->add(rd);
                stats[omp_get_thread_num()].sample(t->low,t->high,t->reads);
                loaded[k-first]=move(t);
            }
            for(auto &d:stats) lengths.data.merge(d);
            lengths.update();
        }
        #pragma omp parallel for schedule(dynamic,1)
        for(int k=first;k<finish;k++) {
            if(bins[k].empty()) continue;
            auto job=move(loaded[k-first]);
            if(!job) job=make_unique<Tile>(k*width,min(nref,(k+1)*width));
            job->run(bins[k]);
            vector<Raw>().swap(bins[k]);
            #pragma omp critical
            result.insert(result.end(),job->calls.begin(),job->calls.end());
        }
        first=finish;
        while(!buffers.empty() && buffers.front().first<finish && (buffers.size()>1 || !carry))
            buffers.pop_front();
        tCall+=now()-c;
    }
    sort(result.begin(),result.end());
    FILE *out=fopen(vcf,"w");
    if(!out) throw runtime_error("Cannot write VCF");
    fprintf(out,"##fileformat=VCFv4.2\n##source=FlankWeave\n##contig=<ID=chr20,length=%d>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n",nref);
    for(auto &v:result) fprintf(out,"chr20\t%d\t.\t%s\t%s\t%d\tPASS\t.\tGT\t%s\n",
        v.pos+1,v.r.c_str(),v.a.c_str(),clamp(int(v.score*4.34),1,999),v.gt.c_str());
    if(fclose(out)) throw runtime_error("VCF I/O");
    fprintf(stderr,"FlankWeave %s %zu records, ref %.3f decode %.3f partition %.3f call %.3f total %.3f s\n",
        platform==SHORT?"ILLUMINA":platform==HIFI?"PACBIO":"ONT",result.size(),tRef,tDecode,tSort,tCall,now());
}
int main(int argc,char **argv) {
    if(argc!=5) {fprintf(stderr,"usage: run.sh reads.bam ref.fa out.vcf threads\n");return 2;}
    try {process(argv[1],argv[2],argv[3],atoi(argv[4]));}
    catch(const exception &e) {fprintf(stderr,"%s\n",e.what());return 1;}
}
