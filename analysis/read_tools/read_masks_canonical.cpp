// Single-pass per-read masks with per-site M,N and distinct observed positions.
// Dorado 5mC/5hmC, implicit canonical C, modkit 0.6.1 combined counts.
#include <htslib/sam.h>
#include <htslib/faidx.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using namespace std;
constexpr int SEEDS=20;
constexpr int N=SEEDS+2; // historical full and p50, then matched seeds
constexpr uint64_t FIRST=20261030;
struct Region {int start,end;size_t id;};
struct Calls {uint32_t mod=0,valid=0,sites=0;};
struct SampleDepth {uint64_t reads=0,read_bp=0,aligned_bp=0;};
struct Cell {uint16_t valid[N]={};uint16_t mod[N]={};};
using Mask=array<uint16_t,N>;
using Output=array<array<Calls,N>,3>;
using Depth=array<SampleDepth,N>;
using RegionMap=unordered_map<string,vector<Region>>;

void check(bool test,const char* why) {
    if(!test) throw runtime_error(why);
}
uint64_t mix64(uint64_t x) {
    x+=0x9e3779b97f4a7c15ULL;
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
Mask masks(const char* name,double fraction) {
    uint64_t h=14695981039346656037ULL;
    for(auto p=(const unsigned char*)name;*p;++p){h^=*p;h*=1099511628211ULL;}
    Mask out;
    out[0]=1;
    for(int k=0;k<SEEDS;++k) {
        double u=double(mix64(h^(FIRST+k))>>11)*(1.0/9007199254740992.0);
        if(k==0)out[1]=u<0.5;
        out[k+2]=u<fraction;
    }
    return out;
}

// A position is always either forward C or reverse G. A CpG dyad is two positions.
int motif(const char* ref,int x,int length) {
    char b=ref[x];
    if(b!='C' && b!='G')return -1;
    int step=b=='C'?1:-1;
    char g=step==1?'G':'C';
    if(x+step<0 || x+step>=length)return -1;
    char second=ref[x+step];
    if(second==g)return 0;
    if(!strchr("ACGT",second) || x+2*step<0 || x+2*step>=length)return -1;
    char third=ref[x+2*step];
    if(!strchr("ACGT",third))return -1;
    return third==g?1:2;
}

int annotate(const bam1_t* r,float cutoff,vector<uint8_t>& state,vector<int>& loci) {
    const bool rev=bam_is_rev(r);
    const int length=r->core.l_qseq;
    auto* seq=bam_get_seq(r);
    loci.clear();
    state.assign(length,0);
    for(int i=0;i<length;++i) {
        const int pos=rev?length-1-i:i;
        if(bam_seqi(seq,pos)==(rev?4:2)) {
            state[pos]=1;
            loci.push_back(pos);
        }
    }
    auto* at=bam_aux_get(r,"MM");
    auto* probs=bam_aux_get(r,"ML");
    check(at && probs && *at=='Z' && probs[0]=='B' && probs[1]=='C',"unexpected MM/ML field");
    const char* text=bam_aux2Z(at);
    const uint32_t entries=bam_auxB_len(probs);
    check(entries%2==0,"uneven C+h and C+m tags");
    uint32_t count=entries/2;
    const uint8_t* ml=probs+6;
    const char* mark=strchr(text,';');
    check(mark && mark-text>=4,"bad MM list");
    const char* second=mark+1;
    check((!strncmp(text,"C+h.",4)&&!strncmp(second,"C+m.",4)) ||
          (!strncmp(text,"C+m.",4)&&!strncmp(second,"C+h.",4)),"expected two implicit C codes");
    size_t span=mark-text;
    check(strlen(second)==span+1 && !memcmp(text+3,second+3,span-2),"C tags at different positions");
    const char* pos=text+4;
    int index=-1, last_explicit=-1;
    uint32_t j=0;
    while(pos<mark){
        check(*pos++==',' && pos<mark && *pos>='0' && *pos<='9',"bad MM delta");
        int value=0;
        while(pos<mark && *pos>='0' && *pos<='9')value=10*value+(*pos++-'0');
        index+=value+1;
        check(index>=0 && index<(int)loci.size() && j<count,"bad MM position");
        const int first=ml[j],other=ml[j+count];
        const int modified=max(first,other),canonical=max(0,255-first-other);
        // The maximum of the three individual probabilities is thresholded first.
        state[loci[index]]=max(modified+0.5f,float(canonical))/256.f<cutoff?0:(canonical>modified?1:2);
        last_explicit=max(last_explicit,loci[index]);
        ++j;
    }
    check(j==count,"ML entry count disagrees with MM");
    return last_explicit;
}

struct Chromosome {
    string name;
    int len;
    vector<uint8_t> context;
    vector<int> site;
    vector<Cell> counts;
    Depth depth{};
    Chromosome(faidx_t* fai,const string& chrom,int length):name(chrom),len(length),context(len),site(len,-1) {
        int n=0;
        char* ref=faidx_fetch_seq(fai,chrom.c_str(),0,len-1,&n);
        check(ref && n==len,"missing reference or length mismatch");
        for(int i=0;i<n;++i)ref[i]=toupper(ref[i]);
        int total=0;
        for(int i=0;i<n;++i) {
            int k=motif(ref,i,n);
            if(k<0)continue;
            context[i]=k+1+(ref[i]=='G'?3:0);
            site[i]=total++;
        }
        free(ref);
        counts.resize(total);
    }
    void add(const bam1_t* r,const Mask& use,const vector<uint8_t>& states,int last_explicit) {
        const bool reverse=bam_is_rev(r);
        bool passed_explicit[7]={};
        auto* cigar=bam_get_cigar(r);
        int refpos=r->core.pos,qpos=0,matches=0;
        for(unsigned k=0;k<r->core.n_cigar;++k){
            int op=bam_cigar_op(cigar[k]),length=bam_cigar_oplen(cigar[k]);
            if(op==BAM_CMATCH || op==BAM_CEQUAL || op==BAM_CDIFF) {
                check(refpos>=0 && refpos+length<=len && qpos+length<=r->core.l_qseq,"CIGAR out of bounds");
                matches+=length;
                for(int j=0;j<length;++j) {
                    const uint8_t call=states[qpos+j],ctx=context[refpos+j];
                    if(!call || !ctx || ((ctx>3)!=reverse))continue;
                    // The local single-motif pileup discards the first matching
                    // implicit call beyond the last explicit MM position.
                    // This compatibility rule is audited on full and p50 tracks.
                    if(qpos+j>last_explicit && !passed_explicit[ctx]){
                        passed_explicit[ctx]=true;
                        continue;
                    }
                    auto& cell=counts[site[refpos+j]];
                    check(cell.valid[0]<65535,"coverage exceeds accumulator");
                    for(int i=0;i<N;++i)cell.valid[i]+=use[i];
                    if(call==2)for(int i=0;i<N;++i)cell.mod[i]+=use[i];
                }
            }
            if(bam_cigar_type(op)&2)refpos+=length;
            if(bam_cigar_type(op)&1)qpos+=length;
        }
        check(qpos==r->core.l_qseq,"CIGAR length differs");
        for(int i=0;i<N;++i)if(use[i]){
            ++depth[i].reads;depth[i].read_bp+=r->core.l_qseq;depth[i].aligned_bp+=matches;
        }
    }
    void aggregate(const vector<Region>& regions,vector<Output>& result,ofstream& depth_file) {
        for(int i=0;i<N;++i) {
            auto v=depth[i];
            depth_file<<name<<'\t'<<i<<'\t'<<len<<'\t'<<v.reads<<'\t'<<v.read_bp<<'\t'<<v.aligned_bp<<'\n';
        }
        for(const auto& reg:regions) {
            check(reg.start>=0 && reg.start<len && reg.start<reg.end,"bad BED interval");
            // Four archived promoters extend beyond a contig. Only on-reference
            // positions can contribute, as in the original site-based aggregation.
            for(int pos=reg.start;pos<min(reg.end,len);++pos) {
                if(site[pos]<0)continue;
                auto& v=counts[site[pos]];
                if(!v.valid[0])continue;
                auto& out=result[reg.id][(context[pos]-1)%3];
                for(int i=0;i<N;++i){
                    out[i].mod+=v.mod[i];out[i].valid+=v.valid[i];out[i].sites+=v.valid[i]>0;
                }
            }
        }
        depth_file.flush();
        cerr<<name<<" "<<depth[0].reads<<" full primary reads, "<<depth[2].reads<<" seed one reads\n";
    }
};

int main(int argc,char** argv){
    try{
        check(argc==8 || (argc==9 && string(argv[8])=="no-test-bam"),
              "usage: read_masks bam ref.fa regions.bed threshold fractionS fractionG destprefix [no-test-bam]");
        static_assert(sizeof(Output)==3*N*3*sizeof(uint32_t));
        const float threshold=stof(argv[4]);
        double fraction_s=stod(argv[5]),fraction_g=stod(argv[6]);
        string prefix=argv[7];
        auto* fai=fai_load3(argv[2],nullptr,nullptr,0);
        auto* file=sam_open(argv[1],"rb");
        check(fai&&file,"missing BAM or reference index");
        auto* header=sam_hdr_read(file);
        check(header,"header missing");
        samFile* sample=nullptr;
        if(argc==8){
            sample=sam_open((prefix+".seed1.bam").c_str(),"wb1");
            check(sample && sam_hdr_write(sample,header)==0,"cannot write seed 1 test header");
        }
        ifstream region_file(argv[3]);
        string chrom,id,kind,strand;
        int start,end;
        RegionMap regions;
        size_t size=0;
        while(region_file>>chrom>>start>>end>>id>>kind>>strand)
            regions[chrom].push_back({start,end,size++});
        check(region_file.eof() && size>0,"malformed BED");
        vector<Output> output(size);
        ofstream depths(prefix+".depth.tsv");
        depths<<"chrom\tindex\tref_bp\tprimary_reads\tread_bp\taligned_match_bp\n";
        unordered_set<string> names,completed;
        auto* r=bam_init1();
        unique_ptr<Chromosome> current;
        int rc=0;
        vector<int> loci;
        vector<uint8_t> state;
        auto flush=[&](){
            if(current){
                current->aggregate(regions.at(current->name),output,depths);
                check(completed.insert(current->name).second,"non-contiguous reference");
                current.reset();
            }
        };
        while((rc=sam_read1(file,header,r))>=0) {
            if(r->core.flag & (BAM_FUNMAP|BAM_FSECONDARY|BAM_FSUPPLEMENTARY))continue;
            const char* reference=sam_hdr_tid2name(header,r->core.tid);
            if(!regions.count(reference))continue;
            if(!current || current->name!=reference){
                flush();
                current=make_unique<Chromosome>(fai,reference,sam_hdr_tid2len(header,r->core.tid));
            }
            const char* q=bam_get_qname(r);
            check(names.insert(q).second,"duplicate primary QNAME");
            check(!(r->core.flag & BAM_FDUP),"flagged duplicate in primary set");
            int last_explicit=annotate(r,threshold,state,loci);
            const auto use=masks(q,reference[0]=='c'?fraction_s:fraction_g);
            if(sample && use[2])check(sam_write1(sample,header,r)>=0,"cannot write seed 1 BAM");
            current->add(r,use,state,last_explicit);
        }
        check(rc==-1,"BGZF or BAM decoding error");
        flush();
        check(completed.size()==regions.size(),"incomplete reference list");
        bam_destroy1(r);sam_hdr_destroy(header);fai_destroy(fai);
        check(sam_close(file)==0,"BAM close error");
        if(sample)check(sam_close(sample)==0,"seed 1 BAM close error");
        ofstream out(prefix+".u32",ios::binary);
        out.write(reinterpret_cast<const char*>(output.data()),output.size()*sizeof(Output));
        out.close();
        check(out.good() && depths.good(),"count output failed");
    }catch(const exception& err){
        cerr<<err.what()<<'\n';return 1;
    }
}
