// Exhaustive E7 census. Edge IDs follow lexicographic (tail,head) order.
// The labelled-host population uses a fixed topological order, without isomorphism quotienting.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <string>
#include <vector>

using Mask = unsigned int;
using Count = std::int64_t;
using Edge = std::pair<int, int>;
using namespace std;
int first_bit(Mask mask) { return countr_zero(mask); }
Mask lowest(Mask mask) { return mask & -mask; }

struct Ratio {
    Count num = 1, den = 1;
    void update(Count x, Count y) {
        if (x * den <= num * y) return;
        auto divisor = gcd(x, y);
        num = x / divisor;
        den = y / divisor;
    }
    void take(Ratio other) { update(other.num, other.den); }
};

struct Stats {
    Count graphs=0, placements=0, bad_label=0, bad_response=0, queries=0;
    Count bad_queries=0, monitored=0, monitored_bad=0, bad_terms=0, positive=0;
    Count markov_checks=0, markov_failures=0;
    Ratio rho, monitored_rho;

    void add(const Stats& s) {
        graphs+=s.graphs; placements+=s.placements; bad_label+=s.bad_label;
        bad_response+=s.bad_response; queries+=s.queries; bad_queries+=s.bad_queries;
        monitored+=s.monitored; monitored_bad+=s.monitored_bad;
        bad_terms+=s.bad_terms; positive+=s.positive;
        markov_checks+=s.markov_checks; markov_failures+=s.markov_failures;
        rho.take(s.rho); monitored_rho.take(s.monitored_rho);
    }

    void write(string scope, string name, int n, string k="", string mask="",
               int ttsp=0, int nonsp=-1) const {
        if (nonsp<0) nonsp=graphs;
        cout<<scope<<','<<name<<','<<n<<','<<k<<','<<mask<<','<<ttsp+nonsp<<','
            <<ttsp<<','<<nonsp<<','<<placements<<','<<bad_label<<','<<bad_response<<','
            <<queries<<','<<bad_queries<<','<<monitored<<','<<monitored_bad<<',';
        if (placements) cout<<rho.num<<'/'<<rho.den;
        cout<<',';
        if (monitored) cout<<monitored_rho.num<<'/'<<monitored_rho.den;
        cout<<','<<bad_terms<<','<<positive<<','<<markov_checks<<','<<markov_failures<<'\n';
    }
};

Count radius_bound(int budget, int radius) {
    static map<pair<int,int>,Count> memo;
    auto key=make_pair(budget,radius);
    if (auto it=memo.find(key); it!=memo.end()) return it->second;
    Count best=0;
    for (int free=0; free<budget; ++free) {
        int remainder=budget-free;
        Count product=1, ways=1, binomial=1;
        while (remainder>=5) { product*=3; remainder-=3; }
        product*=remainder;
        for (int j=1;j<=min(free,radius);++j) {
            binomial=binomial*(free+1-j)/j;
            ways+=binomial;
        }
        best=max(best,product*ways);
    }
    return memo[key]=best;
}

struct Family {
    int n;
    vector<Edge> edges;
    Mask limit;
    vector<bool> spanning, ttsp;
    vector<int> kmin;
    Family(int order, vector<Edge> arcs): n(order),edges(move(arcs)),limit(1U<<edges.size()),
        spanning(limit),ttsp(limit),kmin(limit,99) {
        assert(n<=16 && edges.size()<=15 && is_sorted(edges.begin(),edges.end()));
        for (Mask g=1;g<limit;++g) {
            int a[16][16]={},in[16]={},out[16]={};
            for (Mask b=g;b;b&=b-1) {
                auto [u,v]=edges[first_bit(b)];
                a[u][v]=1; ++in[v]; ++out[u];
            }
            spanning[g]=all_of(in+1,in+n,[](int d){return d>0;})
                     && all_of(out,out+n-1,[](int d){return d>0;});
            if (!spanning[g]) continue;
            int left=n;
            bool changed=true;
            while (changed) {
                changed=false;
                for (int v=1;v<n-1;++v) if (in[v]==1 && out[v]==1) {
                    int u=0,w=0;
                    while (!a[u][v]) ++u;
                    while (!a[v][w]) ++w;
                    a[u][v]=a[v][w]=0;
                    in[v]=out[v]=0;
                    if (a[u][w]) { --out[u]; --in[w]; } else a[u][w]=1;
                    --left; changed=true;
                }
            }
            ttsp[g]=left==2;
            if (ttsp[g]) kmin[g]=0;
            else for (Mask b=g;b;b&=b-1) kmin[g]=min(kmin[g],1+kmin[g^lowest(b)]);
        }
    }

    void paths(Mask g,int u,Mask mask,vector<Mask>& result) const {
        if (u==n-1) { result.push_back(mask); return; }
        for (Mask b=g;b;b&=b-1) {
            auto [a,v]=edges[first_bit(b)];
            if (a==u) paths(g,v,mask|lowest(b),result);
        }
    }

    Stats labeling(Mask o, bool monitored, const vector<Count>& hist) const {
        vector<int> labs;
        int budget=0;
        for (Mask b=o;b;b&=b-1) { labs.push_back(first_bit(b)); budget+=hist[lowest(b)]; }
        Mask end=1U<<labs.size();
        vector<Mask> physical(end);
        vector<Count> coeff(end),weight(end,1);
        Stats s; s.placements=1;
        for (Mask j=1;j<end;++j) {
            int i=first_bit(j);
            Mask x=1U<<labs[i], rem=j&(j-1);
            physical[j]=physical[rem]|x;
            coeff[j]=hist[physical[j]];
            weight[j]=weight[rem]*hist[x];
            s.rho.update(coeff[j],weight[j]);
            s.positive+=(coeff[j]>0);
            s.bad_terms+=(coeff[j]>weight[j]);
            if (popcount(j)>=3) {
                Mask y=1U<<labs[first_bit(rem)];
                ++s.markov_checks;
                s.markov_failures+=(coeff[j]*hist[y]!=hist[x|y]*hist[physical[rem]]);
            }
        }
        s.bad_label=(s.bad_terms>0);
        for (Mask record=1;record<end;++record) {
            Mask free=(end-1)^record;
            vector<Count> by_radius(popcount(free)+1);
            for (Mask j=free;;j=(j-1)&free) {
                by_radius[popcount(j)]+=coeff[record|j];
                if (!j) break;
            }
            Count sum=0;
            for (int r=0;r<int(by_radius.size());++r) {
                sum+=by_radius[r];
                ++s.queries;
                s.bad_queries+=(sum>radius_bound(budget,r));
            }
        }
        s.bad_response=(s.bad_queries>0);
        if (monitored) {
            s.monitored=1; s.monitored_bad=s.bad_label;
            s.monitored_rho=s.rho;
        }
        return s;
    }

    Stats graph(Mask g, Stats* sample=nullptr) const {
        vector<Mask> pp,observed,valid;
        paths(g,0,0,pp);
        vector<bool> monitored(limit);
        vector<Count> hist(limit);
        monitored[0]=ttsp[g];
        for (Mask o=g;o;o=(o-1)&g) observed.push_back(o);
        reverse(observed.begin(),observed.end());
        Stats result; result.graphs=1;
        for (Mask o:observed) {
            monitored[o]=ttsp[g^o];
            for (Mask b=o;b && !monitored[o];b&=b-1)
                monitored[o]=monitored[o^lowest(b)];
            for (Mask p:pp) ++hist[p&o];
            bool admissible=hist[0]>0;
            for (Mask b=o;b && admissible;b&=b-1) admissible=hist[lowest(b)]>0;
            if (admissible) {
                result.add(labeling(o,monitored[o],hist));
                if (sample) valid.push_back(o);
            }
            for (Mask p:pp) hist[p&o]=0;
        }
        if (sample && !valid.empty()) {
            sample->graphs=1;
            mt19937 rng(20261201);
            uniform_int_distribution<int> pick(0,int(valid.size())-1);
            for (int i=0;i<1000;++i) {
                Mask o=valid[pick(rng)];
                for (Mask p:pp) ++hist[p&o];
                sample->add(labeling(o,monitored[o],hist));
                for (Mask p:pp) hist[p&o]=0;
            }
        }
        return result;
    }
};

vector<Edge> complete(int n) {
    vector<Edge> edges;
    for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) edges.emplace_back(i,j);
    return edges;
}
void named(string name,int n,vector<Edge> edges) {
    sort(edges.begin(),edges.end());
    Family f(n,edges);
    Stats sample, all=f.graph(f.limit-1,&sample);
    string k=to_string(f.kmin.back());
    all.write("named",name,n,k);
    sample.write("named_sample",name,n,k);
}
int main() {
    cout<<"scope,name,n,kappa,host_mask,hosts,ttsp,nonsp,placements,c_gt_W_placements,"
        <<"C_gt_M_placements,queries,C_gt_M_queries,monitored_placements,monitored_bad,"
        <<"max_rho,monitored_max_rho,c_gt_W_terms,positive_terms,markov_subsets,markov_failures\n";
    for (int n=4;n<=6;++n) {
        Family f(n,complete(n)); Stats all; map<int,Stats> strata; int nsp=0;
        for (Mask g=1;g<f.limit;++g) if (f.spanning[g]) {
            if (f.ttsp[g]) { ++nsp; Stats{}.write("host","",n,"0",to_string(g),1,0); }
            else {
                Stats per=f.graph(g);
                per.write("host","",n,to_string(f.kmin[g]),to_string(g));
                all.add(per); strata[f.kmin[g]].add(per);
            }
        }
        all.write("order","",n,"","",nsp);
        for (const auto& [k,s]:strata) s.write("chord_stratum","",n,to_string(k));
    }
    vector<Edge> w={{0,1},{0,2},{1,2},{1,3},{2,3}};
    named("W",4,w); w.emplace_back(0,3);
    named("W+",4,w); named("transitive_K5",5,complete(5));
    vector<Edge> doubled=w;
    for(auto [u,v]:w) doubled.emplace_back(u+3,v+3);
    named("double_bridge",7,doubled);
    for(int rows:{2,3}) {
        vector<Edge> grid;
        for(int u=0;u<rows*3;++u) {
            if(u/3+1<rows) grid.emplace_back(u,u+3);
            if(u%3+1<3) grid.emplace_back(u,u+1);
        }
        named(to_string(rows)+"x3_grid",rows*3,grid);
    }
}
