// Enumerate size-25 layers with an 8- or 9-section, or a column with two 7-sections.
// Input is produced by seed.py. All supplied symmetries are checked on the seed.
// The program writes only actual word lists, each transformed by an isometry.
// Usage: family seeds.txt out.txt size [first [stride [end]]]
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#ifdef __BMI2__
#include <immintrin.h>
#endif
using namespace std;
using Code = vector<int>;
using U = uint64_t;
using Pair = __uint128_t;
using Count = unsigned long long;
constexpr int K = 12;
constexpr int N = K*64;
constexpr int col(int w,int j){return (w>>(2*j))&3;}
int distance4(int x,int y){
    unsigned t=x^y;
    return popcount((t|(t>>1))&0x5555u);
}
void require(bool b,const char* msg){if(!b)throw runtime_error(msg);}
int parse(const string& s){
    int a=0;
    for(char ch:s){
        require(ch>='0'&&ch<='3',"symbol");
        a=4*a+ch-'0';
    }
    return a;
}
string show(int a){
    string s(7,'0');for(int j=0;j<7;j++)s[6-j]+=col(a,j);return s;
}
void check(const Code& a){
    for(int i=0;i<int(a.size());i++)for(int j=0;j<i;j++)
        require(distance4(a[i],a[j])>=5,"invalid code");
}
// A cheap isometry, with no assertion that it is canonical. The map key is
// the entire sorted list of images. Choosing any order within ties is safe.
Code relabel(Code a){
    vector<U> r(a.size());
    for(int i=0;i<int(a.size());i++)
        for(int y:a)r[i]+=1ULL<<(6*distance4(a[i],y));
    U scores[7][4]={};
    for(int iter=0;iter<5;iter++){
        for(auto& row:scores)for(U& s:row)s=0;
        for(int i=0;i<int(a.size());i++)
            for(int j=0;j<7;j++)scores[j][col(a[i],j)]+=(r[i]+41)*(r[i]+43);
        for(auto& row:scores){
            U p=1;for(U s:row)p*=2*s+1;
            for(auto& x:row)x=rotl(x,19)^p;
        }
        for(int i=0;i<int(a.size());i++){
            U p=1;
            for(int j=0;j<7;j++)p*=scores[j][col(a[i],j)]*2+1;
            r[i]=rotl(r[i],11)^p;
        }
    }
    using Item=pair<U,int>;
    int sub[7][4];array<pair<array<U,4>,int>,7> place{};
    for(int j=0;j<7;j++){
        array<Item,4> b;
        for(int t=0;t<4;t++)b[t]={scores[j][t],t};
        sort(b.begin(),b.end());
        for(int t=0;t<4;t++){sub[j][b[t].second]=t;place[j].first[t]=b[t].first;}
        place[j].second=j;
    }
    sort(place.begin(),place.end());
    for(int& x:a){
        int y=0;
        for(auto& p:place){int j=p.second;y=4*y+sub[j][col(x,j)];}
        x=y;
    }
    sort(a.begin(),a.end());
    return a;
}
// Convert a permutation of rows to a verified isometry of the six positions.
struct Action{
    int j[6];int p[6][4];
    int operator()(int x)const{
        int y=0;for(int i=0;i<6;i++)y|=p[i][col(x,i)]<<(2*j[i]);return y;
    }
    Action(const Code& a,string perm){
        int h=a.size();string s=perm;sort(s.begin(),s.end());
        require(s==string("012345678").substr(0,h),"row permutation");
        int used=0;
        for(int i=0;i<6;i++){
            j[i]=-1;
            for(int k=0;k<6;k++)if(!(used>>k&1)){
                bool ok=true;int taken=0;
                fill(p[i],p[i]+4,-1);
                for(int z=0;z<h;z++){
                    int x=col(a[z],i),y=col(a[perm[z]-'0'],k);
                    if(p[i][x]!=-1){if(p[i][x]!=y)ok=false;}
                    else if(taken>>y&1)ok=false;
                    p[i][x]=y;taken|=1<<y;
                }
                if(!ok)continue;
                for(int& y:p[i])if(y<0){
                    y=countr_zero(unsigned(15^taken));taken|=1<<y;
                }
                j[i]=k;used|=1<<k;break;
            }
            require(j[i]>=0,"no axis");
        }
        for(int z=0;z<h;z++)require((*this)(a[z])==a[perm[z]-'0'],"symmetry");
    }
};
struct Set{
    alignas(32) U d[K]{};
    Set operator&(const Set& y)const{
        Set r;for(int i=0;i<K;i++)r.d[i]=d[i]&y.d[i];return r;
    }
    void add(int v){d[v/64]|=U(1)<<(v%64);}
    void clear(int v){d[v/64]&=~(U(1)<<(v%64));}
    int size()const{int c=0;for(auto b:d)c+=popcount(b);return c;}
};
int first(U v){return countr_zero(v);}
int first(Pair v){return U(v)?first(U(v)):64+first(U(v>>64));}
int card(U v){return popcount(v);}
int card(Pair v){return popcount(U(v))+popcount(U(v>>64));}
U pack(U x,U m){
#ifdef __BMI2__
    return _pext_u64(x,m);
#else
    U q=0,bit=1;
    while(m){if(x&(m&-m))q|=bit;m&=m-1;bit<<=1;}
    return q;
#endif
}
struct Run{
    int target=26,h,b,c,d,rank;
    Code A,items;
    int seq[3][9]{};
    Set later,same[N],across[N];
    Count firsts=0,joins=0,raw=0,rare=0;
    map<Code,Count> result;
    // Distinct pairs of rows have at most one equal position.
    // For a seven-word start distinguish a section with the fewest equal pairs.
    int value(const Code& a)const{
        int t=0;
        for(int x:a)for(int y:a)if(x<y)t+=distance4(x,y)==5;
        return t;
    }
    void emit(){
        Code z;
        for(int w:A)z.push_back(4*w);
        for(int i=0;i<3;i++)for(int t=0;t<(i==0?b:i==1?c:d);t++)z.push_back(4*items[seq[i][t]]+i+1);
        require(int(z.size())==target,"wrong size");
        for(int j=1;j<=6;j++){
            int f[4]={};for(int w:z)if(++f[col(w,j)]>h)return;
        }
        check(z);raw++;result[relabel(z)]++;
    }
    // A direct uncompressed fallback with no symmetry reductions in the last two groups.
    void plain(const Set& in,const Set& next,int i,int t){
        if(t==(i==1?c:d)){
            if(i==1)plain(next,Set{},2,0);else emit();return;
        }
        Set z=in;
        for(int j=0;j<K;j++)while(z.d[j]){
            int v=64*j+first(z.d[j]);z.clear(v);
            seq[i][t]=v;
            plain(z&same[v],next&across[v],i,t+1);
        }
    }
    template<class W> struct Small {
        Run& R;
        W G[128],H[128],all{};
        int id[128],m=0;
        Small(Run& r,const Set& V):R(r){
            int where[K],off[K],s=0;
            for(int i=0;i<K;i++)if(U z=V.d[i]){
                where[s]=i;off[s++]=m;
                for(;z;z&=z-1)id[m++]=64*i+first(z);
            }
            require(m&&m<=int(sizeof(W)*8),"compressed set");
            all=~W(0)>>(sizeof(W)*8-m);
            for(int i=0;i<m;i++){
                W g=0,h=0;
                for(int j=0;j<s;j++){
                    int t=where[j];
                    g|=W(pack(R.same[id[i]].d[t],V.d[t]))<<off[j];
                    h|=W(pack(R.across[id[i]].d[t],V.d[t]))<<off[j];
                }
                G[i]=g;H[i]=h;
            }
        }
        template<bool last>
        void choose(W v,W future,int need,int depth){
            while(card(v)>=need){
                int j=first(v);v&=v-1;R.seq[last?2:1][depth]=id[j];
                if(need==1){
                    if constexpr(last)R.emit();
                    else if(!R.d)R.emit();
                    else if(card(future&H[j])>=R.d)choose<true>(future&H[j],0,R.d,0);
                    continue;
                }
                W nb=v&G[j];if(card(nb)<need-1)continue;
                if constexpr(last)choose<true>(nb,0,need-1,depth+1);
                else{
                    W rem=future&H[j];if(card(rem)<R.d)continue;
                    choose<false>(nb,rem,need-1,depth+1);
                }
            }
        }
        void try_sizes(){
            for(R.c=min(R.b,R.target-R.h-R.b);2*R.c>=R.target-R.h-R.b;R.c--){
                R.d=R.target-R.h-R.b-R.c;
                W pool=all;
                if(R.b==R.c){
                    int bound=R.seq[0][0];
                    while(pool&&id[first(pool)]<=bound)pool&=pool-1;
                }
                if(R.c!=R.d){choose<false>(pool,all,R.c,0);continue;}
                while(card(pool)>=R.c+R.d){
                    int j=first(pool);pool&=pool-1;
                    R.seq[1][0]=id[j];
                    choose<false>(pool&G[j],pool&H[j],R.c-1,1);
                }
            }
        }
    };
    void finish(const Set& avail){
        firsts++;
        int n=avail.size();if(n<target-h-b)return;
        if(h==7&&b==7&&rank){
            int t=0;
            for(int i=0;i<7;i++)for(int j=0;j<i;j++)
                t+=distance4(items[seq[0][i]],items[seq[0][j]])==5;
            if(t<rank)return;
        }
        joins++;
        if(n<=64)Small<U>(*this,avail).try_sizes();
        else if(n<=128)Small<Pair>(*this,avail).try_sizes();
        else{
            rare++;
            for(c=min(b,target-h-b);2*c>=target-h-b;c--){
                d=target-h-b-c;plain(avail,avail,1,0);
            }
        }
    }
    void second(const Set& in,const Set& avail,int from,int t){
        Set z=in;
        for(int j=from;j<K;j++)while(z.d[j]){
            int k=64*j+first(z.d[j]);z.clear(k);
            seq[0][t]=k;
            if(t+1==b){finish(avail&across[k]);continue;}
            auto s=z&same[k];if(s.size()<b-t-1)continue;
            second(s,avail&across[k],j,t+1);
        }
    }
    void solve(int seed,const vector<Action>& aut){
        double start=double(clock())/CLOCKS_PER_SEC;
        h=A.size();rank=value(A);if(rank==18)rank=0;
        require(target==25,"allowed size");
        if(4*h<target)return;
        require(h>=7,"section size");
        int taken[4096]={};Code roots;
        // Make each orbit an interval of indices. Automorphisms supplied by
        // seed.py form the stabilizer, but also verify each interval directly.
        vector<bool> ok(4096,true);
        for(int i=0;i<4096;i++)for(int x:A)if(distance4(x,i)<4)ok[i]=false;
        for(int x=4095;x>=0;x--)if(ok[x]&&!taken[x]){
            roots.push_back(items.size());
            items.push_back(x);taken[x]=1;
            for(auto& a:aut){
                int y=a(x);require(ok[y],"image not allowed");
                if(!taken[y]){items.push_back(y);taken[y]=1;}
            }
        }
        const int n=items.size();require(n<=N,"candidate overflow");
        // If roots came from a generating subset instead of a group, an orbit
        // could straddle intervals. Check that all supplied maps respect them.
        int loc[4096]={},k=0;
        for(int i=0;i<n;i++){if(k+1<int(roots.size())&&i==roots[k+1])k++;loc[items[i]]=k;}
        for(int x:items)for(auto& a:aut)require(loc[x]==loc[a(x)],"orbit");
        for(int i=0;i<n;i++){
            later.add(i);
            for(int j=0;j<n;j++){
               int z=distance4(items[i],items[j]);
               if(z>=4)across[i].add(j);
               if(z>=5)same[i].add(j);
            }
        }
        int last=-1;
        for(int v:roots){
            while(last<v)later.clear(++last);
            seq[0][0]=v;
            for(b=h==7?7:(target-h+2)/3;b<=h;b++){
                // Test for a second nine explicitly. The case of an empty
                // last section at size 25 is handled above.
                if(b==9){
                    auto has9=[&](auto&& self,Set rem,int need)->bool{
                        if(need==0)return true;
                        for(int j=0;j<K;j++)while(rem.d[j]){
                            int t=64*j+first(rem.d[j]);rem.clear(t);
                            if(self(self,rem&same[t],need-1))return true;
                        }
                        return false;
                    };
                    require(!has9(has9,later&same[v],8),"two nines");
                    continue;
                }
                second(later&same[v],across[v],v/64,1);
            }
        }
        cout<<seed<<" m "<<h<<" orbit roots "<<roots.size()<<" residual "<<n<<" first "<<firsts<<" joins "<<joins<<" wide "<<rare<<" raw "<<raw<<" stored "<<result.size()<<" cpu "<<double(clock())/CLOCKS_PER_SEC-start<<endl;
    }
};
#ifndef LARGE25_LIBRARY
int main(int argc,char** argv){
    if(argc<4)return 1;
    ifstream in(argv[1]);ofstream out(argv[2]);require(in&&out,"file access");
    int target=stoi(argv[3]),first=argc>4?stoi(argv[4]):0,step=argc>5?stoi(argv[5]):1,end=argc>6?stoi(argv[6]):999;
    int seed,h;Count emitted=0,stored=0;
    while(in>>seed>>h){
        Run r;r.target=target;
        for(int j=0;j<h;j++){string s;in>>s;require(s.size()==6,"word length");r.A.push_back(parse(s));}
        check(r.A);int cnt;in>>cnt;vector<Action> aut;
        for(int i=0;i<cnt;i++){string s;in>>s;aut.emplace_back(r.A,s);}
        require(bool(in),"incomplete input");
        if(seed<first||seed>=end||(seed-first)%step)continue;
        r.solve(seed,aut);emitted+=r.raw;stored+=r.result.size();
        for(auto& [w,c]:r.result){
           out<<c;
           for(int x:w)out<<" "<<show(x);
           out<<"\n";
        }
        out.flush();require(bool(out),"write");
    }
    require(in.eof(),"trailing data");
    cout<<"emitted "<<emitted<<" stored "<<stored<<" cpu "<<double(clock())/CLOCKS_PER_SEC<<endl;
}
#endif
