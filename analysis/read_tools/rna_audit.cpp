#include <htslib/sam.h>
#include <openssl/evp.h>
#include <array>
#include <cstdint>
#include <iostream>
#include <string>
#include <stdexcept>
#include <unordered_set>
#include <vector>
#include <cstring>

using Count = int64_t;
void require(bool ok, const char *msg) {
    if (!ok) throw std::runtime_error(msg);
}
struct Digest {
    EVP_MD_CTX* ctx = EVP_MD_CTX_new();
    Digest() {require(EVP_DigestInit_ex(ctx, EVP_sha256(), nullptr)==1,"SHA init");}
    void update(const void* p,size_t n) {
        require(EVP_DigestUpdate(ctx,p,n)==1,"SHA update");
    }
    void add(const bam1_t* b,int nh) {
        const auto &c=b->core;
        const char* q=bam_get_qname(b);
        update(q,strlen(q)+1);
        const int64_t fields[]={c.flag,c.qual,c.tid,c.pos,c.mtid,c.mpos,c.isize,nh,c.n_cigar};
        update(fields,sizeof(fields));
        update(bam_get_cigar(b),c.n_cigar*4);
    }
    std::string end() {
        uint8_t bytes[32]; unsigned n=0;
        require(EVP_DigestFinal_ex(ctx,bytes,&n)==1 && n==32,"SHA end");
        std::string answer;
        for(auto v:bytes) {
            answer+="0123456789abcdef"[v>>4];
            answer+="0123456789abcdef"[v&15];
        }
        return answer;
    }
    ~Digest(){EVP_MD_CTX_free(ctx);}
};

struct Mate {
    int count=0;
    bool mapped=false, proper=false, keep=false, multi=false, absent_nh=false;
};
struct Stats {
    Count records=0,secondary=0,supplementary=0,both=0,primary=0,mapped=0,proper=0,high=0;
    Count qnames=0,incomplete=0,neither_mapped=0,only_one_mapped=0,both_mapped_not_proper=0;
    Count proper_pairs=0,proper_multi=0,proper_nh_missing=0,pass_multi=0;
    Count lost_mapq_both=0,partial=0,kept=0,missing_mate_flag=0,duplicate_primary=0;
    Count secondary_mapped=0,nh_gt1_primary_reads=0,one_nh_gt1=0,more_than_two=0;
    Count pass_nh_gt1_reads=0,pass_nh_missing=0,total_pair_groups=0;
    Count proper_unique_failed=0,proper_multi_failed=0,proper_unique_partial=0,proper_multi_partial=0;
    Count pass_R1=0,pass_R2=0,pass_solo_R1=0,pass_solo_R2=0;
    void group(const Mate& a,const Mate& b,int rows) {
        ++qnames;
        more_than_two+=rows>2;
        if(a.count>1 || b.count>1) ++duplicate_primary;
        int survivors=a.keep+b.keep;
        if(survivors==2) ++kept;
        if(survivors==1) {
            ++partial;
            pass_solo_R1+=a.keep;pass_solo_R2+=b.keep;
        }
        if(a.count!=1 || b.count!=1) {++incomplete;return;}
        ++total_pair_groups;
        one_nh_gt1+=a.multi!=b.multi;
        if(!a.mapped && !b.mapped) ++neither_mapped;
        else if(!a.mapped || !b.mapped) ++only_one_mapped;
        else if(!a.proper || !b.proper) ++both_mapped_not_proper;
        else {
            ++proper_pairs;
            bool multi=a.multi||b.multi;
            proper_multi+=multi;
            proper_nh_missing+=a.absent_nh||b.absent_nh;
            if(survivors==2) pass_multi+=multi;
            if(survivors==0) {
                ++lost_mapq_both;
                if(multi)++proper_multi_failed;else ++proper_unique_failed;
            }
            if(survivors==1) {
                if(multi)++proper_multi_partial;else ++proper_unique_partial;
            }
        }
    }
    void report(){
#define FIELD(k) std::cout<<#k<<'\t'<<k<<'\n'
        FIELD(records);FIELD(secondary);FIELD(supplementary);FIELD(both);FIELD(primary);FIELD(mapped);
        FIELD(proper);FIELD(high);FIELD(qnames);FIELD(incomplete);FIELD(neither_mapped);FIELD(only_one_mapped);
        FIELD(both_mapped_not_proper);FIELD(proper_pairs);FIELD(proper_multi);FIELD(proper_nh_missing);
        FIELD(pass_multi);FIELD(lost_mapq_both);FIELD(partial);FIELD(kept);FIELD(missing_mate_flag);
        FIELD(duplicate_primary);FIELD(secondary_mapped);FIELD(nh_gt1_primary_reads);FIELD(one_nh_gt1);
        FIELD(more_than_two);FIELD(pass_nh_gt1_reads);FIELD(pass_nh_missing);FIELD(total_pair_groups);
        FIELD(proper_unique_failed);FIELD(proper_multi_failed);FIELD(proper_unique_partial);FIELD(proper_multi_partial);
        FIELD(pass_R1);FIELD(pass_R2);FIELD(pass_solo_R1);FIELD(pass_solo_R2);
#undef FIELD
    }
};

int main(int argc,char** argv) {
    try {
        require(argc==4,"usage: rna_audit input raw_or_final expected_pairs");
        const bool raw=std::string(argv[2])=="raw";
        auto* f=sam_open(argv[1],"r");require(f,"open failed");
        if(!raw) hts_set_threads(f,2);
        auto* hdr=sam_hdr_read(f);require(hdr,"header error");
        auto* r=bam_init1();require(r,"record allocation");
        std::unordered_set<std::string> seen;
        seen.reserve(std::stoull(argv[3]));
        Digest digest;Stats stats;Mate pair[2];int nrow=0;
        std::string last;
        int rc;
        while((rc=sam_read1(f,hdr,r))>=0){
            const char* name=bam_get_qname(r);
            if(last!=name){
                if(!last.empty()) stats.group(pair[0],pair[1],nrow);
                last=name;
                require(seen.insert(last).second,"non-contiguous duplicate QNAME");
                pair[0]=Mate{};pair[1]=Mate{};nrow=0;
            }
            ++nrow;++stats.records;
            const int flag=r->core.flag;
            if(flag&0x900){
                stats.secondary+=bool(flag&0x100);stats.supplementary+=bool(flag&0x800);
                stats.both+=(flag&0x900)==0x900;
                stats.secondary_mapped+=!(flag&4);
                continue;
            }
            ++stats.primary;
            if(!(flag&1)||bool(flag&64)==bool(flag&128)){++stats.missing_mate_flag;continue;}
            Mate& mate=pair[(flag&128)?1:0];
            ++mate.count;
            auto* tag=bam_aux_get(r,"NH");int nh=tag?bam_aux2i(tag):-1;
            mate.absent_nh=nh<0;mate.multi=nh>1;
            mate.mapped=!(flag&4);mate.proper=mate.mapped && (flag&2);
            mate.keep=mate.proper && r->core.qual>=20;
            stats.nh_gt1_primary_reads+=mate.multi;
            stats.mapped+=mate.mapped;
            stats.proper+=mate.proper;
            if(mate.keep){
                ++stats.high;stats.pass_nh_gt1_reads+=mate.multi;stats.pass_nh_missing+=mate.absent_nh;
                if(flag&64)++stats.pass_R1;else ++stats.pass_R2;
                digest.add(r,nh);
            }
        }
        if(!last.empty()) stats.group(pair[0],pair[1],nrow);
        require(rc==-1,"record decoding failed");
        bam_destroy1(r);sam_hdr_destroy(hdr);
        require(sam_close(f)==0,"file close failure");
        stats.report();
        std::cout<<"filtered_identity_sha256\t"<<digest.end()<<'\n';
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
