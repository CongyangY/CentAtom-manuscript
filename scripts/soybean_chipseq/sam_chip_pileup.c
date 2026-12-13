// Name-adjacent paired-end SAM from minimap2 -ax sr --secondary=no.
// One count per passing nuclear read end at its aligned 5' base.
#include <stdio.h>
#include <string.h>
#include <stdint.h>
#include <stdlib.h>
#include <inttypes.h>

typedef struct { unsigned chr, pos, rev, mapq; } End;
typedef struct { unsigned primary, q10; } Bin;
static Bin *bins[21];
static unsigned lengths[21];
static uint64_t total, nuclear, cp, mt, unplaced, unmapped, eligible, duplicates, kept, unique, paired;
static uint64_t *keys;
static size_t capacity, used;

static void fail(const char *msg) {
    fprintf(stderr,"sam_chip_pileup: %s\n",msg);
    exit(1);
}

// Store the full packed coordinates, using hashing only to select a bucket.
static size_t slot(uint64_t k) {
    uint64_t h=k;
    h=(h^(h>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    h=(h^(h>>27))*UINT64_C(0x94d049bb133111eb);
    size_t i=(h^(h>>31))&(capacity-1);
    while (keys[i] && keys[i]!=k) i=(i+1)&(capacity-1);
    return i;
}

static int seen(uint64_t k) {
    if (used*10 >= capacity*7) {
        size_t oldsize=capacity;
        uint64_t *old=keys;
        capacity=capacity ? capacity*2 : 1u<<20;
        keys=calloc(capacity,sizeof(*keys));
        if (!keys) fail("hash allocation failed");
        for (size_t i=0;i<oldsize;i++) if (old[i]) keys[slot(old[i])]=old[i];
        free(old);
    }
    size_t i=slot(k);
    if (keys[i]) return 1;
    keys[i]=k;
    used++;
    return 0;
}

static int nuclear_id(const char *name) {
    if (strncmp(name,"Chr",3)!=0 || strlen(name)!=5) return 0;
    int id=atoi(name+3);
    return id>=1 && id<=20 ? id : 0;
}

static End parse_end(char *fields, unsigned flag) {
    total++;
    if (flag&4) { unmapped++; return (End){0}; }
    char *name=strsep(&fields,"\t");
    int chr=nuclear_id(name);
    if (!chr) {
        if (!strcmp(name,"NC_007942.1")) cp++;
        else if (!strcmp(name,"NC_020455.1")) mt++;
        else unplaced++;
        return (End){0};
    }
    nuclear++;
    unsigned pos=atoi(strsep(&fields,"\t")), q=atoi(strsep(&fields,"\t"));
    char *cigar=strsep(&fields,"\t"), *tag=strstr(fields,"\tNM:i:");
    if (!tag) fail("minimap2 NM tag missing");
    unsigned n=0, aligned=0, ref=0, gap=0;
    for (char *c=cigar;*c;c++) {
        if (*c>='0' && *c<='9') { n=n*10+(*c-'0'); continue; }
        switch (*c) {
            case 'M': case '=': case 'X': aligned+=n; ref+=n; break;
            case 'D': ref+=n; gap+=n; break;
            case 'I': gap+=n; break;
            case 'S': case 'H': break;
            default: fail("unexpected short-read CIGAR");
        }
        n=0;
    }
    if (aligned<50 || 10u*(unsigned)atoi(tag+6)>aligned+gap) return (End){0};
    unsigned rev=(flag>>4)&1;
    if (rev) pos+=ref-1;
    if (!pos || pos>lengths[chr]) fail("read outside reference");
    eligible++;
    return (End){chr,pos,rev,q};
}

static void count_end(End e) {
    Bin *b=&bins[e.chr][(e.pos-1)/1000];
    b->primary++;
    kept++;
    if (e.mapq>=10) { b->q10++; unique++; }
}

static void fragment(End a, End b) {
    // 5-bit chr, 2 strand bits and two 28-bit 1-based positions. Zero mate = singleton.
    uint64_t k=((uint64_t)a.chr<<58)|((uint64_t)a.rev<<57)|((uint64_t)b.rev<<56)|
               ((uint64_t)a.pos<<28)|b.pos;
    if (seen(k)) { duplicates+=1+(b.chr!=0); return; }
    count_end(a);
    if (b.chr) { count_end(b); paired+=2; }
}

int main(int argc, char **argv) {
    if (argc!=2) fail("usage: sam_chip_pileup run.qc.tsv < input.sam > counts.tsv");
    char *line=NULL, qname[256];
    size_t size=0;
    End first={0};
    int pending=0;
    while (getline(&line,&size,stdin)>0) {
        if (*line=='@') {
            if (!strncmp(line,"@SQ\tSN:",7)) {
                char *name=line+7, *limit=strchr(name,'\t');
                *limit=0;
                int chr=nuclear_id(name);
                if (chr) {
                    unsigned len=atoi(strstr(limit+1,"LN:")+3);
                    if (!len || len>=(1u<<28) || lengths[chr]) fail("bad or duplicate reference");
                    lengths[chr]=len;
                    bins[chr]=calloc((len+999)/1000,sizeof(Bin));
                    if (!bins[chr]) fail("bin allocation failed");
                }
            }
            continue;
        }
        char *fields=line, *id=strsep(&fields,"\t");
        unsigned flag=atoi(strsep(&fields,"\t"));
        if (flag&(0x100|0x800)) continue;
        End e=parse_end(fields,flag);
        if (flag&64) {
            if (pending || strlen(id)>=sizeof qname) fail("expected adjacent R1/R2");
            strcpy(qname,id);
            first=e;
            pending=1;
        } else {
            if (!(flag&128) || !pending || strcmp(id,qname)) fail("unexpected SAM mate order");
            pending=0;
            if (first.chr && e.chr==first.chr) fragment(first,e);
            else {
                if (first.chr) fragment(first,(End){0});
                if (e.chr) fragment(e,(End){0});
            }
        }
    }
    if (pending || ferror(stdin) || !total) fail("incomplete SAM stream");
    puts("chrom\tstart0\tend0\tall_primary\tunique_mapq10");
    for (int c=1;c<=20;c++) {
        unsigned len=lengths[c];
        if (!len) fail("missing nuclear sequence");
        for (unsigned i=0;i<len;i+=1000) {
            Bin b=bins[c][i/1000];
            printf("Chr%02d\t%u\t%u\t%u\t%u\n",c,i,i+1000<len?i+1000:len,b.primary,b.q10);
        }
    }
    if (fflush(stdout) || ferror(stdout)) fail("count table write failed");
    FILE *qc=fopen(argv[1],"w");
    if (!qc) fail("cannot write QC");
    fprintf(qc,"total_reads\tunmapped\tnuclear_mapped\tchloroplast\tmitochondrion\torganellar\tunplaced\teligible_nuclear\tduplicates\tall_primary\tunique_mapq10\tpaired_kept_ends\tsingle_kept_ends\n");
    uint64_t vals[]={total,unmapped,nuclear,cp,mt,cp+mt,unplaced,eligible,duplicates,kept,unique,paired,kept-paired};
    for (size_t i=0;i<sizeof(vals)/sizeof(*vals);i++) fprintf(qc,"%s%" PRIu64,i?"\t":"",vals[i]);
    fputc('\n',qc);
    return fclose(qc)!=0;
}
