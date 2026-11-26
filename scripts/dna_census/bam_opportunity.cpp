// Complement, NOT input to the graph nominator. One indexed BAM/native chromosome.
// Denominator is aligned high-quality read bases (overlapping mates may both count).
// Private interval mask and unmixed I/D and SA ledgers; no sample evidence in stdout.
#include <htslib/sam.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using std::string;
static void need(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
static bool aln(int op){return op==BAM_CMATCH||op==BAM_CEQUAL||op==BAM_CDIFF;}
static bool good(uint8_t x){return x>=20 && x!=255;}
static char base(const uint8_t* seq,int i){return seq_nt16_str[bam_seqi(seq,i)];}
static bool acgt(char x){return x=='A'||x=='C'||x=='G'||x=='T';}
int main(int argc,char**argv){try{
    need(argc==6,"opportunity BAM native_chr graph_length bin_bp private_output_dir");const char* chr=argv[2];const int64_t L=std::stoll(argv[3]),width=std::stoll(argv[4]);string dir=argv[5];need(L>0&&width>0&&L<INT32_MAX,"invalid chromosome size");samFile* sf=sam_open(argv[1],"rb");need(sf,"BAM open");sam_hdr_t* hdr=sam_hdr_read(sf);need(hdr,"BAM header");int tid=sam_hdr_name2tid(hdr,chr);need(tid>=0&&sam_hdr_tid2len(hdr,tid)==L,"coordinate binding");hts_idx_t* idx=sam_index_load(sf,argv[1]);need(idx,"BAM index");hts_itr_t* it=sam_itr_queryi(idx,tid,0,L);need(it,"BAM interval");bam1_t* b=bam_init1();need(b,"BAM record");
    std::ofstream bins(dir+"/bins.tsv"),mask(dir+"/depth20.bed"),gap(dir+"/gaps.tsv"),sa(dir+"/sa.tsv");need(bins&&mask&&gap&&sa,"output open");bins<<"start0\tend0\tbases_ge1\tbases_ge8\tbases_ge20\tdepth_sum\n";gap<<"name\tmate\tstart0\trev\tcut0\top\tlength\tinsert\n";sa<<"name\tflag\tstart0\tmapq\tcigar\tseq_length\tSA\n";
    uint64_t index_mapped=0,index_unmapped=0,mapped_seen=0;need(hts_idx_get_stat(idx,tid,&index_mapped,&index_unmapped)==0,"BAM index statistics");std::vector<int32_t> diff(L+1);int status;int64_t n=0,filtered=0,missing=0,mq_bad=0,hq=0,nsa=0,ngap=0,npass=0,qbase=0;int64_t prev=-1;
    while((status=sam_itr_next(sf,it,b))>=0){const auto& c=b->core;++n;need(c.tid==tid&&c.pos>=prev&&c.pos>=0&&c.pos<L,"unsorted/incompatible indexed record");prev=c.pos;mapped_seen+=!(c.flag&BAM_FUNMAP);if(c.flag&3844){++filtered;continue;}if(c.qual<20||c.qual==255){++mq_bad;continue;}if(c.l_qseq<=0||bam_get_qual(b)[0]==255){++missing;continue;}++hq;const uint32_t* cig=bam_get_cigar(b);const uint8_t* qual=bam_get_qual(b);const uint8_t* seq=bam_get_seq(b);const char* name=bam_get_qname(b);const int mate=((c.flag&64)!=0)+2*((c.flag&128)!=0);const uint8_t* raw_tag=bam_aux_get(b,"SA");const char* tag=raw_tag?bam_aux2Z(raw_tag):nullptr;if(tag&&*tag){sa<<name<<'\t'<<c.flag<<'\t'<<c.pos<<'\t'<<int(c.qual)<<'\t';for(unsigned j=0;j<c.n_cigar;++j)sa<<bam_cigar_oplen(cig[j])<<bam_cigar_opchr(cig[j]);sa<<'\t'<<c.l_qseq<<'\t'<<tag<<'\n';++nsa;}
        int64_t r=c.pos;int q=0;for(unsigned j=0;j<c.n_cigar;++j){const int op=bam_cigar_op(cig[j]),z=bam_cigar_oplen(cig[j]);need(z>0&&op>=0&&op<=BAM_CDIFF,"unsupported CIGAR");const int consume=bam_cigar_type(op);need(!(consume&1)||q+int64_t(z)<=c.l_qseq,"CIGAR query bound");need(!(consume&2)||r+z<=L,"CIGAR reference bound");
            if(aln(op)){int i=0;while(i<z){while(i<z&&!good(qual[q+i]))++i;int a=i;while(i<z&&good(qual[q+i]))++i;if(i>a){++diff[r+a];--diff[r+i];qbase+=i-a;}}}
            if((op==BAM_CINS||op==BAM_CDEL)&&z>=50){++ngap;if(j&&j+1<c.n_cigar&&aln(bam_cigar_op(cig[j-1]))&&aln(bam_cigar_op(cig[j+1]))&&std::min(bam_cigar_oplen(cig[j-1]),bam_cigar_oplen(cig[j+1]))>=20){const int next=q+(op==BAM_CINS?z:0);need(q>=20 && next+20<=c.l_qseq,"I/D flanks out of read");bool ok=true;for(int i=q-20;i<next+20&&ok;++i)ok=good(qual[i])&&acgt(base(seq,i));if(ok&&mate>=1&&mate<=2){gap<<name<<'\t'<<mate<<'\t'<<c.pos<<'\t'<<int(bool(c.flag&16))<<'\t'<<r<<'\t'<<bam_cigar_opchr(cig[j])<<'\t'<<z<<'\t';if(op==BAM_CINS){for(int i=q;i<next;++i)gap<<base(seq,i);}else gap<<'.';gap<<'\n';++npass;}}}
            if(consume&1)q+=z;
            if(consume&2)r+=z;
        }need(q==c.l_qseq,"CIGAR query consumption");
    }
    need(status==-1&&mapped_seen==index_mapped,"BAM iterator incomplete vs BAI mapped denominator");bam_destroy1(b);hts_itr_destroy(it);hts_idx_destroy(idx);sam_hdr_destroy(hdr);need(sam_close(sf)==0,"BAM close");
    int64_t dep=0,sum=0,mask_start=-1,covered=0,c8=0,c20=0,bsum=0,lo=0,total20=0;for(int64_t p=0;p<L;++p){dep+=diff[p];need(dep>=0,"negative depth");sum+=dep;bsum+=dep;covered+=dep>=1;c8+=dep>=8;c20+=dep>=20;total20+=dep>=20;if(dep>=20&&mask_start<0)mask_start=p;if(dep<20&&mask_start>=0){mask<<mask_start<<'\t'<<p<<'\n';mask_start=-1;}if(p+1-lo==width||p+1==L){bins<<lo<<'\t'<<p+1<<'\t'<<covered<<'\t'<<c8<<'\t'<<c20<<'\t'<<bsum<<'\n';lo=p+1;covered=c8=c20=bsum=0;}}
    if(mask_start>=0)mask<<mask_start<<'\t'<<L<<'\n';
    need(dep+diff[L]==0&&sum==qbase&&n==filtered+missing+mq_bad+hq,"BAM denominator reconciliation");bins.close();mask.close();gap.close();sa.close();need(bins&&mask&&gap&&sa,"BAM output write");std::ofstream rec(dir+"/qc.json");rec<<"{\"indexed_records\":"<<n<<",\"BAI_mapped_verified\":"<<mapped_seen<<",\"flag_excluded\":"<<filtered<<",\"missing_seq_or_quality\":"<<missing<<",\"low_or_unknown_MAPQ\":"<<mq_bad<<",\"HQ_primary\":"<<hq<<",\"HQ_read_bases\":"<<qbase<<",\"bases_at_least20\":"<<total20<<",\"HQ_primary_with_SA\":"<<nsa<<",\"CIGAR_ID_ge50_seen\":"<<ngap<<",\"CIGAR_ID_ge50_Q20_arms\":"<<npass<<"}\n";rec.close();need(bool(rec),"BAM QC write");return 0;
}catch(const std::exception& e){std::cerr<<"opportunity scan: "<<e.what()<<'\n';return 1;}}
