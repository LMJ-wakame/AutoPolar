#include "polar_scl/crc_graph.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <tuple>

namespace polar_scl
{
    namespace
    {
        struct Parent
        {
            double metric;
            std::uint32_t syndrome;
            std::vector<double> alpha;
        };
        struct Branch
        {
            double metric;
            std::uint32_t syndrome;
            std::size_t parent;
            std::vector<Bit> beta;
        };

        // Batches enter and leave in transformed source-prefix order.
        std::vector<Branch> visit(const auto& graph, const std::vector<Parent>& batch,
                                  std::size_t start, std::size_t limit)
        {
            const auto size=batch.front().alpha.size();
            if(size==1)
            {
                std::vector<Branch> out;
                for(std::size_t j=0;j<batch.size();++j)
                {
                    const auto& p=batch[j];
                    const auto a=p.alpha[0];
                    const bool forced=graph.frozen[start] || graph.pivot[start]!=0;
                    const Bit first=(p.syndrome & graph.pivot[start])!=0;
                    const int last=forced ? first : 1;
                    for(Bit b=first;b<=last;++b)
                        out.push_back({p.metric+(b!=(a<0) ? std::abs(a) : 0.0),
                                       p.syndrome^(b ? graph.column[start] : 0u),j,{b}});
                }
                if(out.size()>limit)
                {
                    auto order=[](const Branch& a,const Branch& b)
                    { return std::tie(a.parent,a.beta.front())<std::tie(b.parent,b.beta.front()); };
                    std::nth_element(out.begin(),out.begin()+limit,out.end(),
                        [&](const Branch& a,const Branch& b)
                        { return a.metric!=b.metric ? a.metric<b.metric : order(a,b); });
                    out.resize(limit);
                    std::sort(out.begin(),out.end(),order);
                }
                return out;
            }
            const auto half=size/2;
            std::vector<Parent> child;
            child.reserve(batch.size());
            for(const auto& p:batch)
            {
                std::vector<double> left(half);
                for(std::size_t i=0;i<half;++i)
                {
                    const double a=p.alpha[i], b=p.alpha[i+half];
                    left[i]=(a*b>=0 ? 1.0 : -1.0)*std::min(std::abs(a),std::abs(b));
                }
                child.push_back({p.metric,p.syndrome,std::move(left)});
            }
            auto left=visit(graph,child,start,limit);
            child.clear();
            for(const auto& p:left)
            {
                const auto& a=batch[p.parent].alpha;
                std::vector<double> right(half);
                for(std::size_t i=0;i<half;++i) right[i]=a[i+half]+(1.-2.*p.beta[i])*a[i];
                child.push_back({p.metric,p.syndrome,std::move(right)});
            }
            auto right=visit(graph,child,start+half,limit);
            for(auto& r:right)
            {
                const auto& l=left[r.parent];
                r.beta.resize(size);
                for(std::size_t i=0;i<half;++i)
                {
                    r.beta[i+half]=r.beta[i];
                    r.beta[i]^=l.beta[i];
                }
                r.parent=l.parent;
            }
            return right;
        }

        double channel_cost(const std::vector<double>& a,const std::vector<Bit>& x)
        {
            double cost=0;
            for(std::size_t i=0;i<x.size();++i) if(x[i]!=(a[i]<0)) cost+=std::abs(a[i]);
            return cost;
        }
    }

    CrcGraphRescue::CrcGraphRescue(std::vector<bool> frozen,std::size_t crc_width,
        std::uint32_t polynomial)
        : frozen_(std::move(frozen)),width_(crc_width),polynomial_(polynomial)
    {
        const auto n=frozen_.size();
        const auto k=static_cast<std::size_t>(std::count(frozen_.begin(),frozen_.end(),false));
        if(!std::has_single_bit(n) || width_<1 || width_>31 || k<width_ ||
           polynomial_ >= (std::uint32_t{1}<<width_))
            throw std::invalid_argument("invalid polar length, information dimension or CRC");
        std::vector<std::size_t> info;
        for(std::size_t i=0;i<n;++i) if(!frozen_[i]) info.push_back(i);
        const auto payload=k-width_;
        std::vector<std::uint32_t> columns(n);
        for(std::size_t j=0;j<width_;++j) columns[info[payload+j]]=std::uint32_t{1}<<j;
        std::vector<Bit> unit(payload);
        for(std::size_t i=0;i<payload;++i)
        {
            unit[i]=1;
            const auto word=append_crc(unit,width_,polynomial_);
            const auto x=polar_transform(place_information(word,frozen_));
            std::vector<std::uint64_t> row((n+63)/64);
            for(std::size_t j=0;j<n;++j) row[j/64]|=std::uint64_t{x[j]}<<(j%64);
            generator_.push_back(std::move(row));
            unit[i]=0;
            for(std::size_t j=0;j<width_;++j)
                if(word[payload+j]) columns[info[i]]|=std::uint32_t{1}<<j;
        }
        const auto stages=static_cast<std::size_t>(std::bit_width(n)-1);
        for(unsigned mode=0;mode<3;++mode)
        {
            Graph g;
            g.pivot.resize(n);
            for(std::size_t i=0;i<n;++i)
            {
                std::size_t original=0;
                for(std::size_t j=0;j<stages;++j)
                {
                    const auto dest=mode==0 ? j : mode==1 ? (j+1)%stages : stages-1-j;
                    original|=((i>>j)&1u)<<dest;
                }
                g.original.push_back(original);
                g.frozen.push_back(frozen_[original]);
                g.column.push_back(columns[original]);
            }
            if(std::any_of(graphs_.begin(),graphs_.end(),[&](const Graph& h)
                { return h.original==g.original; })) continue;
            // Rightmost pivots make every forced decision depend only on the past.
            // XOR rows in parallel: bit r of each column stores parity equation r.
            std::uint32_t used=0;
            for(std::size_t i=n;i-- > 0;)
            {
                const auto available=g.column[i]&~used;
                if(!available) continue;
                const auto pivot=available & (0u-available);
                const auto others=g.column[i]^pivot;
                for(auto& c:g.column) if(c & pivot) c^=others;
                used|=pivot;
                g.pivot[i]=pivot;
            }
            graphs_.push_back(std::move(g));
        }
    }

    void CrcGraphRescue::search_basis(const std::vector<double>& llrs,std::size_t budget,bool exact,
                                      RescueDecision& result) const
    {
        const auto n=llrs.size(), blocks=(n+63)/64;
        std::vector<std::size_t> order(n);
        std::iota(order.begin(),order.end(),0);
        std::stable_sort(order.begin(),order.end(),[&](auto i,auto j)
            { return std::abs(llrs[i])>std::abs(llrs[j]); });
        auto rows=generator_;
        std::vector<std::size_t> pivots;
        for(const auto pos:order)
        {
            const auto k=pivots.size();
            if(k==rows.size()) break;
            const auto mask=std::uint64_t{1}<<(pos%64);
            auto it=std::find_if(rows.begin()+k,rows.end(),[&](const auto& row)
                { return (row[pos/64]&mask)!=0; });
            if(it==rows.end()) continue;
            std::iter_swap(rows.begin()+k,it);
            for(std::size_t j=0;j<rows.size();++j)
                if(j!=k && (rows[j][pos/64]&mask))
                    for(std::size_t w=0;w<blocks;++w) rows[j][w]^=rows[k][w];
            pivots.push_back(pos);
        }
        std::vector<std::uint64_t> center(blocks),hard(blocks);
        for(std::size_t j=0;j<n;++j)
            if(llrs[j]<0) hard[j/64]|=std::uint64_t{1}<<(j%64);
        for(std::size_t i=0;i<pivots.size();++i)
            if(llrs[pivots[i]]<0)
                for(std::size_t w=0;w<blocks;++w) center[w]^=rows[i][w];
        std::reverse(rows.begin(),rows.end());
        std::reverse(pivots.begin(),pivots.end());
        const auto active=std::min<std::size_t>(32,pivots.size());
        const double infinity=std::numeric_limits<double>::infinity();
        const double outside=active<pivots.size() ? std::abs(llrs[pivots[active]]) : infinity;
        using Pattern=std::tuple<double,std::uint32_t,unsigned>;
        std::priority_queue<Pattern,std::vector<Pattern>,std::greater<>> frontier;
        frontier.emplace(0,0,0);
        auto candidate=center;
        while(!frontier.empty() && result.basis_queries<budget)
        {
            const auto [lower,mask,length]=frontier.top();
            if(exact && lower>result.path.metric) break;
            frontier.pop();
            candidate=center;
            for(auto flips=mask;flips;flips&=flips-1)
            {
                const auto& row=rows[std::countr_zero(flips)];
                for(std::size_t w=0;w<blocks;++w) candidate[w]^=row[w];
            }
            double cost=0;
            for(std::size_t w=0;w<blocks;++w)
                for(auto diff=candidate[w]^hard[w];diff;diff&=diff-1)
                    cost+=std::abs(llrs[64*w+std::countr_zero(diff)]);
            ++result.basis_queries;
            if(cost<=result.path.metric)
            {
                std::vector<Bit> x(n);
                for(std::size_t j=0;j<n;++j) x[j]=(candidate[j/64]>>(j%64))&1u;
                DecoderPath proposal{cost,polar_transform(x)};
                if(decoder_path_less(proposal,result.path)) result.path=std::move(proposal);
            }
            if(length<active)
            {
                const auto next=std::uint32_t{1}<<length;
                const double weight=std::abs(llrs[pivots[length]]);
                frontier.emplace(lower+weight,mask|next,length+1);
                if(length)
                {
                    const auto last=next>>1;
                    frontier.emplace(lower-std::abs(llrs[pivots[length-1]])+weight,
                                     (mask^last)|next,length+1);
                }
            }
        }
        const double unseen=frontier.empty() ? infinity : std::get<0>(frontier.top());
        result.ml_certified=exact && std::min(unseen,outside)>result.path.metric;
    }

    RescueDecision CrcGraphRescue::decode(const std::vector<double>& llrs,std::size_t list_size,
        std::size_t graph_budget,std::size_t basis_budget,std::size_t retry_width) const
    {
        auto baseline=subtree_ca_decode(llrs,frozen_,list_size,width_,polynomial_).path;
        auto info=extract_information(baseline.u,frozen_);
        if((graph_budget==0 && basis_budget==0 && retry_width<=list_size) ||
           crc_ok(info,width_,polynomial_))
            return {std::move(baseline),0};
        info.resize(info.size()-width_);
        auto [u,x]=encode_payload(info,frozen_,width_,polynomial_);
        DecoderPath best{channel_cost(llrs,x),std::move(u)};
        const auto count=std::min(graph_budget,graphs_.size());
        for(std::size_t g=0;g<count;++g)
        {
            const auto& graph=graphs_[g];
            std::vector<double> a(llrs.size());
            for(std::size_t i=0;i<a.size();++i) a[i]=llrs[graph.original[i]];
            for(const auto& candidate:visit(graph,{{0,0,std::move(a)}},0,list_size))
            {
                for(std::size_t i=0;i<x.size();++i) x[graph.original[i]]=candidate.beta[i];
                const double cost=channel_cost(llrs,x);
                if(cost>best.metric) continue;
                DecoderPath next{cost,polar_transform(x)};
                if(decoder_path_less(next,best)) best=std::move(next);
            }
        }
        RescueDecision result{std::move(best),count};
        double total=0;
        bool integral=true;
        for(double a:llrs) { total+=std::abs(a); integral &= a==std::trunc(a); }
        const bool exact=integral && total<=0x1p50;
        if(basis_budget) search_basis(llrs,basis_budget,exact,result);
        if(retry_width>list_size && !result.ml_certified)
        {
            result.wide_run=true;
            // Reordering floating-point additions changes their rounding. Only
            // share the channel-domain ceiling when both metrics are exact.
            const double ceiling=exact ? result.path.metric :
                                 std::numeric_limits<double>::infinity();
            auto survivors=bounded_subtree_scl_decode(llrs,frozen_,retry_width,ceiling);
            for(auto& path:survivors.paths)
            {
                if(!crc_ok(extract_information(path.u,frozen_),width_,polynomial_)) continue;
                path.metric=channel_cost(llrs,polar_transform(path.u));
                if(decoder_path_less(path,result.path)) result.path=std::move(path);
            }
        }
        return result;
    }
}
