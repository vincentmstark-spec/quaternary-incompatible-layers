// Special necessary condition for a code with all symbol counts >= goal
// and a 21-word first layer A. Select a symbol in a further coordinate.
// If its count in A is f then one of the other three layers must have
// at least ceil((goal-f)/3) occurrences. Select goal words therein including
// enough such occurrences. The output excludes only that configuration.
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
#define BOX_WORDS 48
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
int dist[65536];
uint64_t allowed[6][256][4];
void initialize(){
    for(int x=1;x<65536;x++)dist[x]=dist[x/4]+(x%4!=0);
    for(int k=0;k<=5;k++)for(int y=0;y<256;y++)for(int x=0;x<256;x++)
        if(dist[x^y]>=k)allowed[k][y][x/64]|=1ULL<<(x%64);
}
void verify(const V& a,int minimum){
    for(int i=0;i<int(a.size());i++){
       if(a[i]<0||a[i]>=65536)throw logic_error("outside space");
       for(int j=0;j<i;j++)if(dist[a[i]^a[j]]<minimum)throw logic_error("distance error");
    }
}
struct Search{
    V bucket[4],picked;
    vector<Box> adj[4];
    Box initial;
    int volume=0,chosen=-1,must=0;
    Count visits=0;
    int sequence[4][10];
    using Limits=array<int,4>;
    vector<array<bool,4>> known[4];
    const Set& neighbors(int i,int x,int j){
        Set& tmp=adj[i][x][j];
        if(known[i][x][j])return tmp;
        known[i][x][j]=true;
        unsigned w=bucket[i][x];
        int sz=bucket[j].size();
        for(int k=0;k<sz;k+=64){
           uint64_t mask=0;
           for(int u=k;u<min(k+64,sz);u++)mask|=uint64_t(dist[w^bucket[j][u]]>=6)<<(u-k);
           tmp.a[k/64]=mask;
        }
        return tmp;
    }
    void setup(const V& a,int minimum){
        V words;
        int sizes[8][4]={};
        int count[8][4]={};
        for(int x:a)for(int i=0;i<8;i++)count[i][(x>>(2*i))&3]++;
        for(int z=0;z<256;z++){
            uint64_t p[]={~0ULL,~0ULL,~0ULL,~0ULL};
            for(int y:a){
               auto& u=allowed[5-dist[z^(y>>8)]][y&255];
               for(int j=0;j<4;j++)p[j]&=u[j];
            }
            for(int j=0;j<4;j++)for(uint64_t m=p[j];m;m&=m-1){
               int x=256*z+64*j+countr_zero(m);
               words.push_back(x);for(int i=0;i<8;i++)sizes[i][(x>>(2*i))&3]++;
            }
        }
        volume=words.size();
        int best=0;long long mn=1LL<<62;
        for(int i=7;i>=0;i--){
            for(int j=0;j<4;j++){
                int need=max(1,(minimum-count[i][j]+2)/3);
                long long t=sizes[i][j]+(6-need)*50;
                if(t<mn){mn=t;best=i;chosen=j;must=need;}
            }
        }
        for(int x:words)bucket[(x>>(2*best))&3].push_back(x);
        for(int i=0;i<4;i++){
            int s=bucket[i].size();if(s>64*W)throw logic_error("increase W");
            adj[i].resize(s);
            known[i].assign(s,array<bool,4>{});
            for(int x=0;x<s;x++)initial[i].insert(x);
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
                for(int t=0;t<have;t++)q[i]&=neighbors(j,sequence[j][t],i);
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
           Set r=options;r&=neighbors(j,x,j);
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
            if(s.size()!=8||s.find_first_not_of("0123")!=string::npos)throw logic_error("word");
            int z=0;for(int j=7;j>=0;j--)z=z*4+(s[j]-'0');
            a.push_back(z);
        }
        verify(a,6);Search r;r.setup(a,goal);
        if(r.choose(r.initial,{8,8,8,8},goal,r.chosen,r.initial[r.chosen],r.must,0)){
            verify(r.picked,6);
            if(int(r.picked.size())!=goal)throw logic_error("goal");
            for(int x:a)for(int y:r.picked)if(dist[x^y]<5)throw logic_error("incompatible");
            cout<<"COMPANION FOUND at "<<count<<" pool "<<r.volume<<" cpu "<<double(clock())/CLOCKS_PER_SEC<<endl;
            for(auto& z:{a,r.picked}){for(int x:z){for(int i=0;i<8;i++)cout<<((x>>(2*i))&3);cout<<" ";}cout<<endl;}return 1;
        }
        raw+=copies;count++;visits+=r.visits;
        if(count%500==0)cout<<"through "<<count<<" visits "<<visits<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
    if(!in.eof())throw logic_error("file format");
    cout<<"no required heavy section in a companion of size "<<goal<<" alongside "<<n<<" records "<<count<<" represented "<<raw<<" visits "<<visits<<" CPU "<<double(clock())/CLOCKS_PER_SEC<<endl;
}
