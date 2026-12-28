#define LARGE25_LIBRARY
#include "large25.cpp"
// Each column has occupancy 7,6,6,6.
struct Regular{
    int target=26,h,b,c,d,rank;
    Code A,items;
    int seq[3][9]{};
    Set later,same[N],across[N];
    Count firsts=0,joins=0,raw=0,rare=0;
    map<Code,Count> result;
    // Number of pairs sharing one position in the first section, for diagnostics only.
    int value(const Code& a)const{
        int t=0;
        for(int x:a)for(int y:a)if(x<y)t+=distance4(x,y)==5;
        return t;
    }
    void emit(){
        Code z;
        for(int w:A)z.push_back(4*w);
        int cp[3][6];
        for(int i=0;i<3;i++){
           for(int j=0;j<6;j++)cp[i][j]=seq[i][j];
           sort(cp[i],cp[i]+6);
        }
        if(cp[2][0]<cp[1][0])swap(cp[1],cp[2]);
        for(int i=0;i<3;i++)for(int j=0;j<6;j++)z.push_back(4*items[cp[i][j]]+i+1);
        require(int(z.size())==target,"wrong size");
        for(int j=1;j<=6;j++){
            int f[4]={};for(int w:z)if(++f[col(w,j)]>h)return;
            for(int v:f)if(v<6)return;
        }
        check(z);raw++;result[relabel(z)]++;
    }
    using Freq=__uint128_t;
    static constexpr Freq unit=~Freq(0)/15;
    Freq base=0,feature[N];Set bucket[24];Count calls[13]={};
    static int tail(Freq f){return U(f)?countr_zero(U(f)):64+countr_zero(U(f>>64));}
    static Set both(const Set& x,const Set& y){
        Set z;for(int i=0;i<K;i++)z.d[i]=x.d[i]|y.d[i];return z;
    }
    // On reaching a bucket, at least six letters must eventually coincide.
    // Branch on its least still-used member. If there is a fixed bucket and
    // its count is still below six, it must be used again.
    void fill(Set u,Set v,int x,int y,Freq f,int force=-1){
        calls[x+y]++;
        if(f&(unit<<3))return;
        if(x+y==12){emit();return;}
        if(x==6)u=Set{};
        if(y==6)v=Set{};
        auto w=both(u,v);
        int best=0,ix=-1;
        Set cand;
        if(force>=0){
           ix=force;cand=w&bucket[ix];
        }else{
           // f in 0..7. 4 or 5 means still at least one missing in this cell.
           Freq todo=(f&~(f<<1))&(unit<<2);

           best=999;
           while(todo){
                int j=tail(todo)/4;todo&=todo-1;
                int r=6-int(f>>(j*4)&15);
                Set p=w&bucket[j];
                int n=p.size();if(n<r)return;
                int cost=2*n-(r==2?3:0);
                if(cost<best)best=cost,cand=p,ix=j;
           }
           if(ix<0){
               int j=-1;for(int h=0;h<24;h++)if(((f>>(4*h))&15)<6){j=h;break;}
               ix=j;
               cand=ix>=0?w&bucket[ix]:w;
           }
        }
        int more=(ix>=0&&int(f>>(4*ix)&15)<5)?ix:-1;
        for(int j=0;j<K;j++)while(cand.d[j]){
            int k=64*j+countr_zero(cand.d[j]);cand.d[j]&=cand.d[j]-1;
            U m=U(1)<<(k%64);bool cu=u.d[j]&m,cv=v.d[j]&m;
            u.d[j]&=~m;v.d[j]&=~m;
            if(cu){
                seq[1][x]=k;
                fill(u&same[k],v&across[k],x+1,y,f+feature[k],more);
            }
            if(cv&&x+y){
                seq[2][y]=k;
                fill(u&across[k],v&same[k],x,y+1,f+feature[k],more);
            }
        }
    }
    void finish(const Set& avail){
        firsts++;
        Freq f=base;
        for(int t=0;t<6;t++)f+=feature[seq[0][t]];
        fill(avail,avail,0,0,f);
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
        require(target==25||target==26||target==27||target==29,"allowed sizes");
        if(4*h<target)return;
        require(target==25&&h==7,"balanced frequency pattern only");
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
        for(int x:A)for(int j=0;j<6;j++)base+=Freq(1)<<(4*(4*j+col(x,j)));
        for(int i=0;i<n;i++){
           feature[i]=0;
           for(int j=0;j<6;j++){
              int p=4*j+col(items[i],j);bucket[p].add(i);
              feature[i]|=Freq(1)<<(4*p);
           }
        }
        int last=-1;
        for(int v:roots){
            
            while(last<v)later.clear(++last);
            seq[0][0]=v;
            b=6;
            second(later&same[v],later&across[v],v/64,1);
        }
        for(auto h:calls)cout<<h<<" ";
        cout<<seed<<" m "<<h<<" orbit roots "<<roots.size()<<" residual "<<n<<" first "<<firsts<<" joins "<<joins<<" wide "<<rare<<" raw "<<raw<<" stored "<<result.size()<<" cpu "<<double(clock())/CLOCKS_PER_SEC-start<<endl;
    }
};
int main(int argc,char** argv){
    if(argc<4)return 1;
    ifstream in(argv[1]);ofstream out(argv[2]);require(in&&out,"file access");
    int target=stoi(argv[3]),first=argc>4?stoi(argv[4]):0,step=argc>5?stoi(argv[5]):1,end=argc>6?stoi(argv[6]):999;
    int seed,h;Count emitted=0,stored=0;
    while(in>>seed>>h){
        Regular r;r.target=target;r.c=r.d=6;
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
