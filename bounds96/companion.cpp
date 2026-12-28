// Check all admissible companion words and search for a second layer.
// Partition by a single coordinate, then branch by the first bucket whose
// occupancy attains a necessary threshold. Tighten the threshold whenever
// an earlier bucket is known to have smaller occupancy.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using Count=unsigned long long;
using V=vector<int>;
#ifndef BOX_WORDS
#define BOX_WORDS 9
#endif
constexpr int W=BOX_WORDS;
struct Set{
    uint64_t a[W]={};
    int size()const{int z=0;for(auto x:a)z+=popcount(x);return z;}
    void insert(int i){a[i>>6]|=1ULL<<(i&63);}
    Set& operator&=(const Set& b){for(int i=0;i<W;i++)a[i]&=b.a[i];return *this;}
    int take(){
       for(int j=W-1;j>=0;j--)if(a[j]){
           int z=63-countl_zero(a[j]);a[j]^=1ULL<<z;return 64*j+z;
       }
       throw logic_error("empty");
    }
};
using Box=array<Set,4>;
int dist[16384];
void initialize(){
    for(int x=1;x<16384;x++)dist[x]=dist[x/4]+(x%4!=0);
}
void verify(const V& a,int minimum){
    for(int i=0;i<int(a.size());i++){
       if(a[i]<0||a[i]>=16384)throw logic_error("outside space");
       for(int j=0;j<i;j++)if(dist[a[i]^a[j]]<minimum)throw logic_error("distance error");
    }
}
struct Search{
    V bucket[4],picked;
    vector<Box> adj[4];
    Box initial;
    int volume=0;
    Count visits=0;
    int sequence[4][10];
    using Limits=array<int,4>;
    void setup(const V& a){
        V words;
        int sizes[7][4]={};
        for(int x=0;x<16384;x++){
            bool ok=true;
            for(int y:a)if(dist[x^y]<4){ok=false;break;}
            if(ok){
               words.push_back(x);for(int j=0;j<7;j++)sizes[j][(x>>(2*j))&3]++;
            }
        }
        volume=words.size();
        int best=0;long long mn=1LL<<62;
        for(int i=6;i>=0;i--){
            long long s=0;for(long long q:sizes[i])s+=q*q*q;
            int lowest=*min_element(sizes[i],sizes[i]+4);
            s=s/4+3LL*lowest*lowest*lowest;
            if(s<mn)mn=s,best=i;
        }
        for(int x:words)bucket[(x>>(2*best))&3].push_back(x);
        for(int i=0;i<4;i++){
            int s=bucket[i].size();if(s>64*W)throw logic_error("increase W");
            adj[i].resize(s);
            for(int x=0;x<s;x++){
                initial[i].insert(x);
                int a=bucket[i][x];
                for(int j=0;j<4;j++)for(int y=0;y<int(bucket[j].size());y++)
                  if(dist[a^bucket[j][y]]>=5)adj[i][x][j].insert(y);
            }
        }
    }
    bool solve(const Box& p,Limits lim,int left){
        if(left==0)return true;
        int cnt=0,sum=0;
        for(int i=0;i<4;i++)if(lim[i]){
           lim[i]=min(lim[i],p[i].size());
           if(lim[i]){cnt++;sum+=lim[i];}
        }
        if(sum<left)return false;
        // A bucket already capped by a failed branch must not lower the
        // next threshold. Subtract its cap and average over unprocessed buckets.
        int missing=left;
        unsigned mask=0;
        for(int j=0;j<4;j++)if(lim[j])mask|=1u<<j;
        while(mask&&sum>=left){
            int threshold=(missing+cnt-1)/cnt;
            int j=-1,lowest=100000;
            for(unsigned v=mask;v;v&=v-1){
                int i=countr_zero(v);
                int score=lim[i]<threshold?-1:p[i].size();
                if(score<lowest)lowest=score,j=i;
            }
            mask^=1u<<j;cnt--;
            if(lim[j]>=threshold){
                int need=max(threshold,left-(sum-lim[j]));
                if(choose(p,lim,left,j,p[j],need,0))return true;
                sum-=lim[j]-threshold+1;lim[j]=threshold-1;
            }
            missing-=lim[j];
        }
        return false;
    }
    bool choose(const Box& p,const Limits& lim,int left,int j,Set options,int need,int have){
        visits++;
        if(have>=need){
            Box q{};auto sub=lim;sub[j]=0;
            for(int i=0;i<4;i++)if(sub[i]){
                q[i]=p[i];
                for(int t=0;t<have;t++)q[i]&=adj[j][sequence[j][t]][i];
            }
            if(solve(q,sub,left-have)){
                for(int t=0;t<have;t++)picked.push_back(bucket[j][sequence[j][t]]);
                return true;
            }
        }
        if(have>=min(left,lim[j]))return false;
        while(true){
           int n=options.size();if(!n||have+n<need)return false;
           int x=options.take();sequence[j][have]=x;
           Set r=options;r&=adj[j][x][j];
           if(choose(p,lim,left,j,r,need,have+1))return true;
        }
    }
};
int main(int argc,char** argv){
    if(argc<4)return 2;
    int n=stoi(argv[2]),goal=stoi(argv[3]);initialize();
    ifstream in(argv[1]);if(!in)return 3;
    Count copies,count=0,visits=0,raw=0;
    while(in>>copies){
        V a;
        for(int i=0;i<n;i++){
            string s;in>>s;
            if(s.size()!=7||s.find_first_not_of("0123")!=string::npos)throw logic_error("word");
            int z=0;for(int j=6;j>=0;j--)z=z*4+(s[j]-'0');
            a.push_back(z);
        }
        verify(a,5);Search r;r.setup(a);
        if(r.solve(r.initial,{9,9,9,9},goal)){
            verify(r.picked,5);
            if(int(r.picked.size())!=goal)throw logic_error("goal");
            for(int x:a)for(int y:r.picked)if(dist[x^y]<4)throw logic_error("incompatible");
            cout<<"COMPANION FOUND at "<<count<<endl;return 1;
        }
        raw+=copies;count++;visits+=r.visits;
        if(count%500==0)cout<<"through "<<count<<" visits "<<visits<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
    if(!in.eof())throw logic_error("file format");
    cout<<"no companion size "<<goal<<" alongside "<<n<<" records "<<count<<" represented "<<raw<<" visits "<<visits<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
}
