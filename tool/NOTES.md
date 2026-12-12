# FlankWeave 0.1.0

FlankWeave calls diploid germline SNVs and short indels on chr20. The three execution profiles are separate CPU runs for Illumina, PacBio HiFi and Oxford Nanopore DNA. No GPU work is performed.

## Algorithm

### Reading and partitioning

The first read group with a PL tag selects the model. PACBIO and ONT select the long-read paths. ILLUMINA and a missing PL select short reads. The reader maps the files, uses the FASTA index to unwrap and uppercase independent ranges, and inflates independent BGZF members in parallel. It carries incomplete BAM records across batches. For short reads it tries partitioning on likely record-aligned block boundaries and checks that successive record lengths reach each proposed boundary. A failed partition is parsed again as a single continuous stream.

The program walks the BAM once. Read pointers are binned into padded tiles with disjoint output coordinates. The tiles are 32,768 bases for Illumina and 131,072 for long reads. A tile is closed only after the stream advances far enough, or at end of input. Buffers stay live until their last dependent tile finishes. Within a tile the program expands the packed bases, walks the CIGAR, and records aligned segments for mapping reference positions back into each read. It supports M, =, X, gaps, skipped sequence, clips and CG-encoded long CIGARs.

Unmapped, duplicate, secondary and QC-failed records are skipped. Short-read supplementary records are skipped. Long-read supplementary alignments must have mapping quality at least 10 and span at least 500 reference bases. Mapping quality zero excludes long reads and gives very low weight to short reads. A small per-site table keyed by fragment name reduces duplicate evidence from overlapping mates or split alignments. Its bounded collision search can miss some duplicates at very high depth.

### Substitutions

An inexpensive base-quality-filtered pileup proposes sites. A second pass over the active reads reweights the alleles using mapping quality, base quality, distance from aligned and clipped ends and, on short reads, local counts of low-quality bases, pairing and mismatch burden. It also measures strand balance and clean support. The strongest non-reference allele competes with the reference and the next alternative.

For weighted counts x and y, a common score is x log(0.5/e) + y log(0.5/(1-e)). This is a log likelihood ratio for an equal mixture against a single allele with error probability e for the competing observation. Reversing the roles of reference and alternate helps distinguish heterozygous from homozygous alternate calls. The model changes e and the evidence requirements by technology and reliability. Filters address low support, strong strand or mapping imbalance, and weak sequence context. A third supported allele with little reference evidence can give GT 1/2. In shallow short-read tiles there is a narrow exception for a single very clean CpG transition with reference support. I chose it after checking error counts by sequence context in subsamples.

### Short-read indels

The program slides each CIGAR gap in both directions across identical sequence to find the whole interval of equivalent placements. It groups evidence by interval and length change. It also searches for a matching distal flank of a soft clip to seed gaps. The support requirement varies with depth. Adjacent seeds are joined and boundaries can extend through a neighboring tandem repeat to reach a more informative flank.

The caller projects each interval and two extra bases on each side into the reads. A local flank search can reposition a clipped boundary. It avoids extending a naturally truncated read by matching another copy of the motif. It collects candidate haplotypes from observed strings, groups near matches by length and Hamming distance, and checks end-of-read discrepancies against the dominant haplotype. This lets different CIGAR placements and combinations of nearby edits contribute to one sequence. The genotype test uses the strongest two strings, weighted support, exact internal matches, reference status and an error estimate based on gap size, number of interchangeable placements and motif periodicity. Low-depth repeat calls can use one clean molecule for a second length. The chosen local haplotypes supersede individual pileup substitutions within the window.

### Long reads

Nearby well-supported biallelic substitutions provide markers. In each 512-base block the caller groups reads into two local sets by orienting overlapping markers and accumulating votes. It excludes markers within and immediately around the block to avoid using a site as its own phase evidence. The groups affect genotype scoring. Output genotypes are unphased.

For homopolymers the program measures the distribution of observed run lengths given the reference length and strand-adjusted base. It collects counts from the current and previous batches, samples fewer common short runs, reduces contributions from some likely variants and regularizes sparse rows with a platform-dependent length-error model. It tests diploid pairs of observed lengths and the reference length using a mixture likelihood. Tagged reads favor their assigned group with a 93 to 7 mixture. Both orientations are considered. Filters use support, strand bias, run length, linkage and a penalty for extra alleles. The ONT path allows substantially more length noise than the HiFi path.

Other long-read indels use flanking CIGAR projections, a histogram of lengths, quality-weighted sequence consensus within each length, and a likelihood test with strand and marker evidence. These paths also cover complex runs with many non-run bases or flank mismatches.

### VCF representation

The caller trims common flanks and retains an anchor for pure gaps. It can separate an indel and independent substitutions after a one-gap alignment, or two same-direction shifts in distinct repeat runs with an exact intervening match. It keeps more complex local replacements together. The largest allowed length difference in a record is 75 bases. Calls are sorted before writing. QUAL is a heuristic ranking score. The genotype and the decision to emit the record are the primary outputs.

## Workflow

The command takes a coordinate-sorted BAM, indexed FASTA, output path and CPU thread count. The FASTA index is read from the FASTA path with .fai appended. The sequential BAM reader does not require the BAI. The runtime needs only these inputs and the compiled executable. Development scoring is separate.

| Files | Role |
| --- | --- |
| `tool.json`, `build.sh`, `run.sh` | CPU profiles, C++20 build, executable entry point |
| `bam.hpp`, `driver.hpp` | Reference, BGZF and BAM parsing, partitioning, parallel scheduling and single-sample VCF 4.2 output |
| `main.cpp` | Tile and read structures, projection, pileup, gap intervals, candidate processing and allele trimming |
| `snv.hpp`, `local.hpp` | Fragment handling, SNV evidence and Illumina haplotype calling |
| `phase.hpp`, `runs.hpp`, `long.hpp` | Local marker grouping, run-length calibration and long-read genotyping |
| `normalize.hpp` | Splitting simple haplotype edits for VCF output |

Build uses g++, OpenMP and the installed libz.so.1 runtime through locally declared inflate interfaces. The wrapper also invokes the build if the executable is missing. The benchmark can build once before timing. Calls go to the requested VCF and a brief timing breakdown goes to standard error.

### Development commands

I ran these commands from the writable work directory. The initial baseline used the early implementation of the same entry points.

```bash
variantcaller/build.sh
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa dev.vcf 8
FLANK_DEBUG=1 variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa dev.vcf 8 2>dev.log
python3 -B check.py dev.vcf
python3 reduced.py
bash test.sh | tee base.txt
```

I repeated the development checks during editing. I used diagnostic logs to examine discrepancies, read counts and changes of genotype. For example, these commands ran the final version and the alternate encoding and sanitizer checks. The helper scripts are transcribed at the end of this report so they can be recreated outside the caller.

```bash
python3 -B headers.py
python3 -B recode.py
bash test.sh build > stabilized.txt
bash smoke.sh > smoke.txt
bash safety.sh > safelog.txt
```

I measured the final build by copying source and scripts into a directory without any existing executable. The shell below is Bash.

```bash
mkdir -p clean/variantcaller
cp variantcaller/{build.sh,run.sh,*.cpp,*.hpp,tool.json} clean/variantcaller/
clean/variantcaller/build.sh
for k in 1 2 3 4 5 6 7; do
 /usr/bin/time -f '%e s %M KiB' clean/variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa final.vcf 8
 cmp dev.vcf final.vcf || exit 1
done
for t in 1 2 4; do
 clean/variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa check$t.vcf $t
 cmp final.vcf check$t.vcf || exit 1
done
for p in eqx cg default hifi ont; do
 for t in 1 8; do
  clean/variantcaller/run.sh $p.bam ../dev/mini/ref.fa $p$t.vcf $t
 done
 cmp ${p}1.vcf ${p}8.vcf || exit 1
done
for p in eqx cg default; do cmp final.vcf ${p}8.vcf || exit 1; done
python3 -B verify.py final.vcf part?.vcf {eqx,cg,default,hifi,ont}8.vcf
python3 -B check.py final.vcf
python3 -B clusters.py
```

## References

I used the supplied task description, `../TASK.md`, the VCF validation and metric definitions in `../score.py`, and the supplied `../dev/mini/` data. No external research references or other callers' implementations were used.

## Development results

All measurements here come from the supplied 1 Mb Illumina slice or transformations of that slice. I used its truth during development and threshold selection. These results are in-sample estimates.

### Accuracy

The output contained 1,792 records. The supplied validate_vcf check passed. Additional checks found zero reference mismatches, no overlapping records and a diploid GT on every line.

I filtered both callsets by whether the zero-based start position was inside confident.bed. The strict comparison requires the same position, REF and unordered pair of called allele strings. An allele length change defines the indel category in this proxy. The mean of the two exact F1 scores was **0.991550**.

| Exact comparison | Truth | Calls | FN | FP | Precision | Recall | F1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SNP | 1,354 | 1,355 | 2 | 3 | 0.99779 | 0.99852 | 0.99815 |
| Indel | 234 | 231 | 5 | 2 | 0.99134 | 0.97863 | 0.98495 |

A second, local check enumerated unphased assignments to two reference strings in small clusters of differing records. All three differing clusters had an identical possible pair of haplotypes in truth and calls. This gave local proxy F1 of 1.00000 for both types. A separate check included the exactly matching records too, grouping records within 30 bases of the current interval. All 1,447 clusters admitted a common pair of sequences. This test can be optimistic, especially for ambiguous phase, complex records and BED edges. The official hap.py and vcfeval comparison was unavailable in the environment.

### Depth and implementation changes

I split fragments into seven buckets using the integer value of the opaque hexadecimal name modulo seven. Each of seven test BAMs combined two adjacent buckets, keeping mates together. Each retains about two sevenths of the input, nominally about 10×. The subsets overlap, so their averages describe sensitivity to sampling on this one window. The local check used clusters of differences within 20 bases and skipped enumeration for clusters with 15 or more differing records.

| Version and data | Exact SNP F1 | Exact indel F1 | Local SNP F1 | Local indel F1 |
| --- | ---: | ---: | ---: | ---: |
| Initial, full slice | 0.99225 | 0.93506 | 0.99630 | 0.98272 |
| Final, full slice | 0.99815 | 0.98495 | 1.00000 | 1.00000 |
| Initial, mean over subsets | 0.94053 | 0.79417 | 0.94355 | 0.83075 |
| Final, mean over subsets | 0.96495 | 0.92447 | 0.96616 | 0.93239 |

The final local indel F1 ranged from 0.91641 to 0.95876 on the subsets. Counting independent fragments and checking flanking qualities improved SNP precision. Projecting across repeats and accepting some weaker second alleles improved indel recall. Allowing single-molecule evidence also produced false positives. Splitting compound calls increased strict agreement even in cases where the implied haplotypes already matched.

### Runtime and checks

The initial eight-thread run took 0.14 s and peaked at 185,100 KiB RSS. In seven eight-thread clean-build runs of the final caller, external wall times in seconds were 0.08, 0.07, 0.10, 0.08, 0.07, 0.07 and 0.07. Median wall time was **0.07 s** and maximum reported peak RSS was **173,480 KiB**. These are repeated runs with a likely warm filesystem cache, timed from the wrapper through output, excluding compilation. The clock reports hundredths of a second. Parallel FASTA conversion and parallel BAM partitioning reduced fixed and serial work. This small input does not exercise the memory footprint of multiple full-size batches.

The clean build gave byte-identical calls with 1, 2, 4 and 8 threads. Re-encoding the same alignments using explicit match and mismatch CIGAR operations or a CG tag also gave identical output. Removing the PL field preserved the Illumina output. Setting PL to PACBIO or ONT exercised both dispatch paths with the same short reads. Both passed validation and were deterministic at one and eight threads. These checks provide no long-read accuracy estimate.

A separate address and undefined-behavior sanitizer build with 4,100,000-byte batches completed the short-read and header tests without a sanitizer diagnostic. The Illumina results still agreed byte for byte. The ONT dispatch test changed from 1,717 to 1,715 records with this batch-size override. Long-read calibration uses accumulated batches and can depend on where those boundaries fall.

## Limits

Only a single Illumina window was available. Real long-read quality and speed, performance in hidden difficult regions, whole-chromosome runtime and peak memory, and head-to-head comparisons were not measured because those inputs and comparison tools were unavailable. The long-read parameters are modeling choices without long-read validation here. No GPU was allocated or used.

The caller assumes coordinate-sorted chr20 input, a matching FASTA and FAI, one technology per BAM and the specified read-name layout. It targets small germline changes. It can miss alleles without an alignment or a usable flanking anchor, particularly across long repeats, in segmental duplications and at low depth. Slippage, correlated sequencing errors and strand bias can resemble true variation. Calibration can be biased by real polymorphisms. Highly complex local changes may remain as a single replacement. QUAL is uncalibrated and this prototype has no clinical validation.

### Reproducing the development helpers

The following Bash block recreates the temporary helper scripts in a separate development working directory with the same relative input paths. These scripts are for evaluation only. The build and run entry points do not load them or any truth data.

```bash
cat > check.py <<'END_HELPER'
import gzip,sys,itertools,bisect
from pathlib import Path
sys.path.insert(0,'..')
import score
dev=Path('../dev/mini')
ref=score.read_contig(dev/'ref.fa','chr20').upper()
bed=[int(v) for l in open(dev/'confident.bed') for v in l.split()[1:]]
def vcf(f):
    for line in f:
        if line.startswith('#'):continue
        c,p,i,r,a,q,F,I,_,g=line.strip().split('\t')
        p=int(p)-1
        if bisect.bisect_right(bed,p)%2==0 or F not in ('PASS','.'): continue
        al=[r]+a.split(',')
        a,b=sorted(al[int(x)] for x in g.split(':')[0].replace('|','/').split('/'))
        yield (p,r,a,b)
def ty(x):
    return int(len(x[1])!=len(x[2]) or len(x[1])!=len(x[3]))
def haps(l,lo,hi):
    result=set()
    for flip in itertools.product([0,1],repeat=max(0,len(l)-1)):
        a=b='';p=lo
        for (j,r,x,y),k in zip(l,(0,)+flip):
            a+=ref[p:j]+(y if k else x)
            b+=ref[p:j]+(x if k else y)
            p=j+len(r)
        a+=ref[p:hi];b+=ref[p:hi]
        result.add(tuple(sorted((a,b))))
    return result
truth=set(vcf(gzip.open(dev/'truth.vcf.gz','rt')))
def measure(query,show):
    diff=sorted(truth^query)
    exact=[len([x for x in truth&query if ty(x)==t]) for t in (0,1)]
    stats=[[sum(ty(x)==t for x in group) for t in (0,1)] for group in [truth,query]]
    def display(tag,good):
        f=[]
        for i in (0,1):
            tru,called=stats[0][i],stats[1][i]
            tp,pt=good[0][i],good[1][i]
            pr=pt/called;re=tp/tru
            f.append(2*pr*re/(pr+re))
            print('%s %s truth=%d called=%d FN=%d FP=%d P=%.5f R=%.5f F1=%.5f'%(tag,['SNP','INDEL'][i],tru,called,tru-tp,called-pt,pr,re,f[-1]))
        print('mean %.6f'%(sum(f)/2))
    display('exact',[exact,exact])
    good=[exact[:],exact[:]]
    while diff:
        start=diff[0][0];end=start+1
        a=[];b=[]
        while diff and diff[0][0]<end+20:
            x=diff.pop(0)
            (a if x in truth else b).append(x)
            end=max(end,x[0]+len(x[1]))
        ok=len(a)+len(b)<15 and haps(a,start,end)&haps(b,start,end)
        if ok:
            for i,arr in enumerate((a,b)):
                for x in arr:good[i][ty(x)]+=1
            if show>1:print('equiv',a,b)
        elif show:print(start+1, 'truth',[(p+1,r,x,y) for p,r,x,y in a], 'calls',[(p+1,r,x,y) for p,r,x,y in b])
    display('local',good)
for f in sys.argv[1:]:
    score.validate_vcf(Path(f),ref)
    print(f)
    measure(set(vcf(open(f))),2 if len(sys.argv)==2 else 0)
END_HELPER
cat > reduced.py <<'END_HELPER'
import gzip,struct,zlib
from pathlib import Path
d=gzip.open('../dev/mini/reads.bam').read()
def i(a):return struct.unpack_from('<i',d,a)[0]
p=8+i(4);count=i(p);p+=4
for _ in range(count):p+=8+i(p)
hdr=d[:p]
def write(name,raw):
    with open(name,'wb') as out:
        for j in list(range(0,len(raw),60000))+[len(raw)]:
            b=raw[j:j+60000]
            c=zlib.compress(b,1,wbits=-15)
            out.write(bytes.fromhex("1f8b08040000000000ff060042430200")+struct.pack('<H',len(c)+25)+c+struct.pack('<II',zlib.crc32(b),len(b)))
def sample():
    a=[bytearray(hdr) for x in range(7)]
    pos=p
    while pos<len(d):
        end=pos+i(pos)+4
        key=int(d[pos+36:pos+52],16)%7
        for k in [key,(key+1)%7]:a[k]+=d[pos:end]
        pos=end
    for k,v in enumerate(a):write('part%d.bam'%k,v)
if __name__=='__main__':sample()
END_HELPER
cat > headers.py <<'END_HELPER'
from reduced import *
for name,pl in [('hifi',b'PL:PACBIO'),('ont',b'PL:ONT'),('default',b'XX:unspecified')]:
    s=hdr.replace(b'PL:ILLUMINA',pl)
    write(name+'.bam',s[:4]+struct.pack('<I',i(4)+len(s)-len(hdr))+s[8:]+d[p:])
END_HELPER
cat > recode.py <<'END_HELPER'
from reduced import *
a=bytearray(hdr)
b=bytearray(hdr)
ref=''.join(open('../dev/mini/ref.fa').read().splitlines()[1:]).upper()
while p<len(d):
    e=p+i(p)+4; p+=4
    n=struct.unpack_from('<H',d,p+12)[0]
    cg=p+32+d[p+8]
    l=i(p+16)
    s=i(p+4)
    q=cg+n*4
    words=[i(cg+4*j) for j in range(n)]
    v=[]
    pos=s; j=0
    for w in words:
        size=w//16;op=w%16
        if op==0:
            for z in range(size):
                x=(d[q+j//2]>>(4*(1-j%2)))&15
                newop=7 if '=ACMGRSVTWYHKDBN'[x]==ref[pos] else 8
                if v and newop==v[-1]%16:v[-1]+=16
                else:v.append(16+newop)
                j+=1;pos+=1
        else:
            v.append(w)
            if op in (4,1):j+=size
            if op in (2,3):pos+=size
    def pack(fmt,*vals):return struct.pack('<'+fmt,*vals)
    a+=pack('I',e-p+4*(len(v)-n))+d[p:p+12]+pack('H',len(v))+d[p+14:cg]+pack('%dI'%len(v),*v)+d[q:e]
    b+=pack('I',e-p+16)+d[p:p+12]+pack('H',2)+d[p+14:cg]+pack('II',l*16+4,(pos-s)*16+3)+d[q:e]+b'CGBI'+pack('I',n)+d[cg:q]
    p=e
write('eqx.bam',a)
write('cg.bam',b)
END_HELPER
cat > verify.py <<'END_HELPER'
import sys, re
from pathlib import Path
sys.path.insert(0, '..')
import score
D=Path('../dev/mini')
ref=score.read_contig(D/'ref.fa','chr20').upper()
for f in sys.argv[1:]:
 p=Path(f)
 score.validate_vcf(p,ref)
 n=0;prev=0
 for r in score._read_records(p):
    i=r.position-1
    assert ref[i:i+len(r.ref)]==r.ref
    assert i>=prev,(i,prev)
    prev=i+len(r.ref)
    assert re.fullmatch(r'\d+[/|]\d+',r.genotype)
    n+=1
 print(p,n,'passed')
END_HELPER
cat > clusters.py <<'END_HELPER'
exec(open('check.py').read().split('def measure')[0])
calls=list(vcf(open('final.vcf')))
assert len(calls)==len(set(calls))
pairs=sorted([(x,0) for x in truth]+[(x,1) for x in calls])
n=diff=0
while pairs:
    left=right=pairs[0][0][0]
    sides=[[],[]]
    while pairs and pairs[0][0][0]<=right+30:
        x,i=pairs.pop(0); sides[i].append(x); right=max(right,x[0]+len(x[1]))
    for seq in sides:
        assert all(a[0]+len(a[1])<=b[0] for a,b in zip(seq,seq[1:]))
    assert haps(sides[0],left,right)&haps(sides[1],left,right)
    n+=1
    diff+=sides[0]!=sides[1]
print(n,diff)
END_HELPER
cat > test.sh <<'END_HELPER'
#!/bin/bash
set -e
if [ "$1" = build ]; then variantcaller/build.sh; fi
FLANK_DEBUG=1 variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa dev.vcf 8 2>dev.log
for k in {0..6}; do
 FLANK_DEBUG=1 variantcaller/run.sh part$k.bam ../dev/mini/ref.fa part$k.vcf 8 2>part$k.log
done
python3 -B check.py dev.vcf part?.vcf
END_HELPER
cat > smoke.sh <<'END_HELPER'
#!/bin/bash
set -e
for type in hifi ont default;do
 variantcaller/run.sh $type.bam ../dev/mini/ref.fa $type.vcf 8
done
python3 -B check.py default.vcf hifi.vcf ont.vcf
cmp default.vcf dev.vcf
END_HELPER
cat > safety.sh <<'END_HELPER'
#!/bin/bash
set -eu
g++ -std=c++20 -O1 -g -DBATCH_BYTES=4100000 -fsanitize=address,undefined -fno-sanitize-recover=all -fopenmp variantcaller/main.cpp -o safety -l:libz.so.1
for t in 8 1; do
 ./safety ../dev/mini/reads.bam ../dev/mini/ref.fa safe$t.vcf $t
 cmp dev.vcf safe$t.vcf
done
for p in ont hifi; do
 ./safety $p.bam ../dev/mini/ref.fa safe$p.vcf 8
done
python3 -B check.py safe*.vcf
END_HELPER
```
