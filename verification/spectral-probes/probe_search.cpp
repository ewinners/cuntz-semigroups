#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

using Mask = std::uint64_t;
using Clock = std::chrono::steady_clock;
static int pop(Mask m) { return __builtin_popcountll(m); }
static int bit(Mask m) { return __builtin_ctzll(m); }
static Mask one(int j) { return Mask{1} << j; }
static int sign_class(int x, int p) {
    x %= p;
    if (x < 0) x += p;
    return std::min(x, p - x);
}
static Mask label(int x, int p) { return one(sign_class(x, p) - 1); }

struct Lens {
    int a, b, ratio;
    Mask weights, cross;
};
struct Instance {
    int p, count;
    Mask all;
    std::vector<std::vector<Lens>> groups;
    std::vector<Mask> constraints;
    explicit Instance(int prime) : p(prime), count((p - 1)/2),
        all(one(count) - 1), groups(count + 1) {
        std::vector<int> inv(p);
        for (int a = 1; a < p; ++a) {
            for (int b = 1; b < p; ++b)
                if ((a*b)%p == 1) { inv[a] = b; break; }
        }
        for (int a = 1; a <= count; ++a)
            for (int b = a + 1; b <= count; ++b) {
                int ratio = std::min(sign_class(a*inv[b], p), sign_class(b*inv[a], p));
                groups[sign_class(a*b,p)].push_back(
                    {a, b, ratio, label(a,p) | label(b,p), label(a+b,p) | label(a-b,p)});
            }
        std::unordered_set<Mask> ds;
        for (const auto &g : groups)
            for (size_t i = 0; i < g.size(); ++i)
                for (size_t j = i + 1; j < g.size(); ++j) {
                    if (g[i].ratio == g[j].ratio) continue;
                    ds.insert((g[i].weights ^ g[j].weights) | (g[i].cross ^ g[j].cross));
                }
        constraints.assign(ds.begin(), ds.end());
        std::sort(constraints.begin(), constraints.end(),
            [](Mask a, Mask b) { return pop(a) != pop(b) ? pop(a) < pop(b) : a < b; });
        // If a proper subset already occurs, the larger inequality is redundant.
        std::vector<Mask> keep;
        for (Mask c : constraints) {
            bool redundant = false;
            for (Mask s = (c-1)&c; s; s = (s-1)&c) {
                if (ds.count(s)) { redundant = true; break; }
            }
            if (!redundant) keep.push_back(c);
        }
        constraints.swap(keep);
    }
    bool verify(Mask probes) const {
        // Check the original spectra directly, including every discarded inequality.
        for (const auto &g : groups)
            for (size_t i = 0; i < g.size(); ++i)
                for (size_t j = i + 1; j < g.size(); ++j)
                    if (g[i].ratio != g[j].ratio &&
                        (g[i].weights & probes) == (g[j].weights & probes) &&
                        (g[i].cross & probes) == (g[j].cross & probes)) return false;
        return true;
    }
};
struct Solver {
    const Instance &in;
    unsigned long long nodes = 0;
    int best;
    Mask witness;
    const Clock::time_point start = Clock::now();
    explicit Solver(const Instance &v) : in(v), best(v.count), witness(v.all) {}
    double seconds() const { return std::chrono::duration<double>(Clock::now()-start).count(); }
    void report(const char *event, int k) const {
        std::cout << "{\"event\":\"" << event << "\",\"p\":" << in.p
            << ",\"k\":" << k << ",\"constraints\":" << in.constraints.size()
            << ",\"nodes\":" << nodes << ",\"elapsed_seconds\":" << seconds()
            << ",\"probes\":[";
        bool comma = false;
        for (int j=0; j<in.count; ++j) if (witness & one(j)) {
            if (comma) std::cout << ",";
            comma=true; std::cout << j+1;
        }
        std::cout << "]}" << std::endl;
    }
    std::vector<Mask> unhit(const std::vector<Mask>& cs, Mask x) const {
        std::vector<Mask> result;
        result.reserve(cs.size());
        for (Mask m : cs) if (!(m&x)) result.push_back(m);
        return result;
    }
    void greedy() {
        Mask w=0;
        auto left=in.constraints;
        while (!left.empty()) {
            std::array<int,64> incidence{};
            for (Mask c : left) for (Mask v=c; v; v&=v-1) ++incidence[bit(v)];
            int j=std::max_element(incidence.begin(),incidence.end())-incidence.begin();
            w|=one(j); left=unhit(left,one(j));
        }
        if (!in.verify(w)) throw std::runtime_error("bad greedy witness");
        best=pop(w); witness=w;
    }
    bool search(const std::vector<Mask>& left, Mask avail, Mask chosen, int slots) {
        ++nodes;
        if (left.empty()) { witness=chosen; return true; }
        if (slots<=0) return false;
        if ((nodes & ((1ULL<<24)-1))==0) report("working",pop(chosen)+slots);
        std::array<int,64> count{};
        Mask branch=0, packed=0;
        int width=65, packing=0;
        for (Mask c : left) {
            Mask options=c&avail;
            int n=pop(options);
            if (n==0) return false;
            if (n<width) { width=n; branch=options; }
            if (!(packed&options)) {
                packed|=options;
                if (++packing>slots) return false;
            }
            for (Mask v=options;v;v&=v-1) ++count[bit(v)];
        }
        const int max_inc=*std::max_element(count.begin(),count.end());
        if (size_t(slots)*max_inc < left.size()) return false;
        while (branch) {
            int pick=-1;
            for (Mask v=branch; v; v&=v-1) {
                int j=bit(v);
                if (pick<0 || count[j]>count[pick]) pick=j;
            }
            Mask x=one(pick);
            avail &= ~x; branch &= ~x;
            if (search(unhit(left,x),avail,chosen|x,slots-1)) return true;
        }
        return false;
    }
    void run() {
        greedy(); report("upper_bound",best);
        for (int k=(in.count+4)/5; k<best; ++k) {
            // Translating the nonempty probe set multiplicatively makes 1 a member.
            if (search(unhit(in.constraints,one(0)),in.all&~one(0),one(0),k-1)) {
                if (!in.verify(witness) || pop(witness)>k) throw std::runtime_error("invalid solution");
                best=pop(witness); break;
            }
            report("excluded",k);
        }
        if (!in.verify(witness) || pop(witness)!=best) throw std::runtime_error("verification failed");
        report("optimal",best);
    }
};
int main(int argc,char** argv) {
    const int first=argc>1?std::stoi(argv[1]):17;
    const int last=argc>2?std::stoi(argv[2]):127;
    if (first<17 || last>127) throw std::runtime_error("orders must lie between 17 and 127");
    for (int p=first;p<=last;++p) {
        bool prime=true;
        for(int d=2;d*d<=p;++d) if(p%d==0) prime=false;
        if(!prime) continue;
        Instance instance(p); Solver solver(instance); solver.run();
    }
}

