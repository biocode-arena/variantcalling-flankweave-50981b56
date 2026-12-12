#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <omp.h>
using namespace std;
using Byte = unsigned char;
using U32 = uint32_t;
inline int32_t i32(const void *p) {int32_t x; memcpy(&x,p,4); return x;}
inline uint16_t u16(const void *p) {uint16_t x; memcpy(&x,p,2); return x;}
struct File {
    const Byte *data;
    size_t size;
    File(const char *path) {
        int f=open(path,O_RDONLY);
        struct stat st;
        if(f<0 || fstat(f,&st) || !st.st_size) throw runtime_error(string("Cannot read ")+path);
        size=st.st_size;
        data=(const Byte*)mmap(nullptr,size,PROT_READ,MAP_PRIVATE,f,0);
        close(f);
        if(data==MAP_FAILED) throw runtime_error("mmap");
        madvise((void*)data,size,MADV_SEQUENTIAL);
    }
    ~File() {munmap((void*)data,size);}
};
enum Platform {SHORT, HIFI, ONT};
Platform platform=SHORT;
unique_ptr<char[]> refStorage;
string_view genome;
int nref;
inline int code(char c) {return (c>>1)&3;} // A C T G
const char bases[]="ACTG";
void readReference(const char *path) {
    File fasta(path);
    const char *s=(const char*)fasta.data, *end=s+fasta.size;
    while(s<end) {
        const char *e=(const char*)memchr(s,'\n',end-s);
        if(!e) e=end;
        if(e-s>=6 && !memcmp(s,">chr20",6) && (e==s+6 || s[6]<=' ')) {
            s=e+1;
            break;
        }
        s=e+1;
    }
    if(s>=end) throw runtime_error("No chr20 in reference");
    // Use the FASTA index to divide the conversion into independent line
    // ranges. Each thread writes directly into the final, unwrapped sequence.
    FILE *index=fopen((string(path)+".fai").c_str(),"r");
    int bases=0,bytes=0;
    long long offset=0;
    char line[1024];
    if(index) {
        while(fgets(line,sizeof line,index))
            if(sscanf(line,"chr20\t%d\t%lld\t%d\t%d",&nref,&offset,&bases,&bytes)==4) break;
        fclose(index);
    }
    if(nref<1 || bases<1 || bytes<bases || offset!=s-(const char*)fasta.data ||
       offset+1LL*((nref-1)/bases)*bytes+(nref-1)%bases >= (long long)fasta.size)
        throw runtime_error("Invalid or missing reference index");
    refStorage.reset(new char[nref]);
    char *dst=refStorage.get();
    #pragma omp parallel for schedule(static)
    for(int i=0;i<nref;i+=bases) {
        const char *src=s+size_t(i/bases)*bytes;
        int n=min(bases,nref-i);
        for(int j=0;j<n;j++) dst[i+j]=src[j]&~32;
    }
    genome=string_view(dst,nref);
}
// Minimal ABI declarations for the system zlib runtime. BGZF members are
// independent gzip streams with a 16-bit total size in the BC extra field.
extern "C" {
struct Inflater {
    const Byte *src; unsigned avail; unsigned long in;
    Byte *dst; unsigned space; unsigned long out;
    const char *msg; void *state;
    void *(*allocate)(void*,unsigned,unsigned);
    void (*release)(void*,void*); void *ctx;
    int kind; unsigned long adler, reserved;
};
const char *zlibVersion();
int inflateInit2_(Inflater*,int,const char*,int);
int inflate(Inflater*,int);
int inflateReset(Inflater*);
int inflateEnd(Inflater*);
}
struct Block { const Byte *p; unsigned compressed,unpacked,offset; };
struct Buffer {unique_ptr<Byte[]> buf; const Byte *end; vector<unsigned> seams;};
#ifndef BATCH_BYTES
#define BATCH_BYTES (320*1024*1024)
#endif
class Reader {
    File file;
    size_t off=0;
public:
    explicit Reader(const char *p):file(p) {}
    bool done() const {return off==file.size;}
    Buffer batch(const Byte *tail,size_t carry) {
        vector<Block> blocks;
        size_t n=carry;
        if(n>=BATCH_BYTES) throw runtime_error("BAM record exceeds batch size");
        while(off<file.size && n<BATCH_BYTES) {
            const Byte *p=file.data+off;
            if(file.size-off<26 || p[0]!=31 || p[1]!=139 || u16(p+12)!=0x4342)
                throw runtime_error("Invalid BGZF block");
            unsigned bsize=1u+u16(p+16);
            if(bsize<26 || off+bsize>file.size) throw runtime_error("BGZF length");
            unsigned usize=i32(p+bsize-4);
            if(usize>65536) throw runtime_error("BGZF ISIZE");
            if(usize) blocks.push_back({p,bsize,usize,(unsigned)n});
            n+=usize;
            off+=bsize;
        }
        Buffer a{unique_ptr<Byte[]>(new Byte[n+64]),nullptr,{}};
        a.end=a.buf.get()+n;
        if(carry) memcpy(a.buf.get(),tail,carry);
        int bad=0;
        #pragma omp parallel reduction(+:bad)
        {
            Inflater z{};
            if(inflateInit2_(&z,-15,zlibVersion(),sizeof z)) abort();
            #pragma omp for schedule(dynamic,8)
            for(int i=0;i<(int)blocks.size();++i) {
                const Block &b=blocks[i];
                inflateReset(&z);
                int skip=12+u16(b.p+10);
                z.src=b.p+skip; z.avail=b.compressed-skip;
                z.dst=a.buf.get()+b.offset; z.space=b.unpacked;
                if(inflate(&z,4)!=1 || z.space) bad++;
            }
            inflateEnd(&z);
        }
        if(bad) throw runtime_error("BGZF decoding failed");
        // A block boundary is a useful possible split point for short reads.
        // The partitioner verifies that the records actually land on it.
        for(size_t j=24;j<blocks.size();j+=24) a.seams.push_back(blocks[j].offset);
        if(!blocks.empty()) {
            size_t first=(blocks.front().p-file.data)/4096*4096;
            size_t last=off/4096*4096;
            if(last>first) madvise((void*)(file.data+first),last-first,MADV_DONTNEED);
        }
        return a;
    }
};
int chr=-1;
const Byte *header(const Byte *p) {
    if(memcmp(p,"BAM\1",4)) throw runtime_error("BAM magic");
    int l=i32(p+4);
    istringstream lines(string((const char*)p+8,l));
    string line;
    while(getline(lines,line)) {
        if(!line.starts_with("@RG\t")) continue;
        size_t k=line.find("\tPL:");
        if(k==string::npos) continue;
        string s=line.substr(k+4,line.find_first_of("\t\r",k+4)-(k+4));
        if(s=="PACBIO") platform=HIFI;
        if(s=="ONT") platform=ONT;
        break;
    }
    p+=8+l;
    int nr=i32(p); p+=4;
    for(int j=0;j<nr;++j) {
        int len=i32(p);
        if(!strcmp((const char*)p+4,"chr20")) chr=j;
        p+=8+len;
    }
    if(chr<0) throw runtime_error("No chr20 in BAM header");
    return p;
}
struct Raw {
    const Byte *p;
    int start() const {return i32(p+4);}
    int mq() const {return p[9];}
    int flag() const {return u16(p+14);}
    int len() const {return i32(p+16);}
    int nc() const {return u16(p+12);}
    const Byte *cigar() const {return p+32+p[8];}
    const Byte *packed() const {return cigar()+4*nc();}
    const Byte *qualities() const {return packed()+(len()+1)/2;}
    int span() const {
        if(nc()==1 && ((*cigar()&15)==0)) return len();
        int s=0;
        for(int k=0;k<nc();++k) {
            unsigned w=i32(cigar()+4*k);
            if(0x18d & (1<<(w&15))) s+=w>>4;
        }
        return s;
    }
    // Exceptionally long CIGARs may be encoded as a CG:B:I tag.
    const Byte *longCigar(int &count) const {
        const Byte *stop=p+i32(p-4);
        for(const Byte *a=qualities()+len();a+8<=stop;) {
            if(memcmp(a,"CGBI",4)==0) {count=i32(a+4); return a+8;}
            char type=a[2]; a+=3;
            if(type=='Z'||type=='H') {
                auto q=(const Byte*)memchr(a,0,stop-a);
                if(!q) break;
                a=q+1;
            } else {
                int n=1;
                if(type=='B') {type=*a; n=i32(a+1); a+=5;}
                int size=(type=='c'||type=='C'||type=='A')?1:(type=='s'||type=='S')?2:type=='d'?8:4;
                a+=size_t(n)*size;
            }
        }
        return cigar();
    }
};
