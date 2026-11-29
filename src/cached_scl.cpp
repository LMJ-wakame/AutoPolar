#include "polar_scl/construction.hpp"
#include "prefix_probe.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <span>
#include <stdexcept>
#include <tuple>

namespace polar_scl
{
    namespace
    {
        struct Input
        {
            double metric;
            std::vector<double> alpha;
        };
        struct Survivor
        {
            double metric;
            std::size_t parent;
            std::vector<Bit> beta;
        };
        struct Choice
        {
            double metric;
            std::size_t parent;
            Bit bit;
        };

        // Invariant: both input and output batches are in global prefix lexicographic order.
        std::vector<Survivor> visit(const std::vector<Input>& batch, std::size_t start,
            const std::vector<std::size_t>& info, std::size_t limit, bool exact_sums,
            DecoderStats& stats, double ceiling, double& discarded, bool shortcuts)
        {
            const auto size = batch.front().alpha.size();
            const auto count = info[start+size] - info[start];
            const bool rep = count == 1 && info[start+size] != info[start+size-1];
            if(shortcuts && exact_sums && size >= 4 && count > 1)
            {
                // Every non-hard word costs at least min |alpha| extra.
                // Even an intermediate prefix off the hard path pays this bound.
                double hidden=std::numeric_limits<double>::infinity(), worst=0;
                for(const auto& p:batch)
                {
                    double light=std::numeric_limits<double>::infinity();
                    for(double a:p.alpha) light=std::min(light,std::abs(a));
                    hidden=std::min(hidden,p.metric+light);
                    worst=std::max(worst,p.metric);
                }
                const bool isolated=hidden>ceiling;
                if(isolated || (batch.size()==limit && hidden>worst))
                {
                    std::vector<Survivor> hard;
                    bool complete=true;
                    for(std::size_t i=0;i<batch.size();++i)
                    {
                        const auto& p=batch[i];
                        std::vector<Bit> beta(size);
                        for(std::size_t j=0;j<size;++j) beta[j]=p.alpha[j]<0;
                        bool valid=true;
                        if(count!=size)
                        {
                            auto u=polar_transform(beta);
                            for(std::size_t j=0;j<size;++j)
                                if(u[j] && info[start+j]==info[start+j+1]) { valid=false; break; }
                        }
                        if(valid) hard.push_back({p.metric,i,std::move(beta)});
                        else if(!isolated) { complete=false; break; }
                    }
                    if(complete)
                    {
                        ++stats.certified_subtrees;
                        discarded=std::min(discarded,hidden);
                        return hard;
                    }
                }
            }
            if(size == 1 || (exact_sums && (count == 0 || rep)))
            {
                if(size == 1) ++stats.leaf_steps;
                else if(rep) ++stats.repetition_nodes;
                else ++stats.rate0_nodes;
                std::vector<Choice> choices;
                for(std::size_t p = 0; p < batch.size(); ++p)
                {
                    double zeros = batch[p].metric, ones = zeros;
                    for(double a : batch[p].alpha)
                    {
                        if(a < 0) zeros -= a;
                        else ones += a;
                    }
                    if(zeros<=ceiling) choices.push_back({zeros,p,0});
                    if(count && ones<=ceiling) choices.push_back({ones,p,1});
                }
                if(count) stats.path_splits += batch.size();
                if(choices.size() > limit)
                {
                    ++stats.sorts;
                    std::nth_element(choices.begin(),choices.begin()+limit,choices.end(),
                        [](const Choice& a,const Choice& b)
                        { return std::tie(a.metric,a.parent,a.bit)<std::tie(b.metric,b.parent,b.bit); });
                    discarded=std::min(discarded,choices[limit].metric);
                    choices.resize(limit);
                    std::sort(choices.begin(),choices.end(),[](const Choice& a,const Choice& b)
                    { return std::tie(a.parent,a.bit)<std::tie(b.parent,b.bit); });
                }
                std::vector<Survivor> out;
                for(auto c : choices) out.push_back({c.metric,c.parent,std::vector<Bit>(size,c.bit)});
                return out;
            }
            const auto half = size/2;
            std::vector<Input> child;
            for(const auto& p : batch)
            {
                std::vector<double> a(half);
                for(std::size_t j=0;j<half;++j)
                {
                    const auto x=p.alpha[j], y=p.alpha[j+half];
                    a[j]=(x*y>=0 ? 1.0 : -1.0)*std::min(std::abs(x),std::abs(y));
                }
                child.push_back({p.metric,std::move(a)});
            }
            auto left = visit(child,start,info,limit,exact_sums,stats,ceiling,discarded,shortcuts);
            if(left.empty()) return {};
            child.clear();
            for(const auto& p : left)
            {
                const auto& a=batch[p.parent].alpha;
                std::vector<double> right(half);
                for(std::size_t j=0;j<half;++j)
                    right[j]=a[j+half]+(1.0-2.0*p.beta[j])*a[j];
                child.push_back({p.metric,std::move(right)});
            }
            auto right = visit(child,start+half,info,limit,exact_sums,stats,ceiling,discarded,shortcuts);
            for(auto& p : right)
            {
                const auto& sibling=left[p.parent];
                std::vector<Bit> combined(size);
                for(std::size_t j=0;j<half;++j)
                {
                    combined[j]=sibling.beta[j]^p.beta[j];
                    combined[j+half]=p.beta[j];
                }
                p.parent=sibling.parent;
                p.beta=std::move(combined);
            }
            return right;
        }
    }

    static DecodeResult tree_decode(const std::vector<double>& llrs,
        const std::vector<bool>& frozen,std::size_t list_size,double ceiling,double& discarded,
        bool shortcuts=false)
    {
        validate_decoder_inputs(llrs,frozen,list_size);
        bool integral=true;
        double total=0;
        std::vector<std::size_t> info(llrs.size()+1);
        for(std::size_t j=0;j<llrs.size();++j)
        {
            total+=std::abs(llrs[j]);
            integral &= llrs[j]==std::trunc(llrs[j]);
            info[j+1]=info[j]+!frozen[j];
        }
        DecodeResult result;
        auto paths=visit({{0,llrs}},0,info,list_size,integral && total<=0x1p50,result.stats,
                         ceiling,discarded,shortcuts);
        for(auto& p : paths) result.paths.push_back({p.metric,polar_transform(p.beta)});
        std::sort(result.paths.begin(),result.paths.end(),decoder_path_less);
        return result;
    }

    DecodeResult cached_scl_decode(const std::vector<double>& llrs,
                                   const std::vector<bool>& frozen,std::size_t list_size)
    {
        double discarded=std::numeric_limits<double>::infinity();
        return tree_decode(llrs,frozen,list_size,discarded,discarded);
    }

    DecodeResult subtree_scl_decode(const std::vector<double>& llrs,
        const std::vector<bool>& frozen,std::size_t list_size)
    {
        double discarded=std::numeric_limits<double>::infinity();
        return tree_decode(llrs,frozen,list_size,discarded,discarded,true);
    }

    DecodeResult bounded_subtree_scl_decode(const std::vector<double>& llrs,
        const std::vector<bool>& frozen,std::size_t list_size,double maximum_metric)
    {
        if(!(maximum_metric>=0)) throw std::invalid_argument("invalid path metric ceiling");
        double discarded=std::numeric_limits<double>::infinity();
        return tree_decode(llrs,frozen,list_size,maximum_metric,discarded,true);
    }

    // Width one needs one source word and one stack of shared child LLRs.
    // beta is transformed in place while unwinding. u stays in source order.
    static void scalar_visit(std::span<const double> alpha, std::span<double> scratch,
        std::span<Bit> beta, DecoderPath& path, const std::vector<bool>& frozen,
        std::size_t start, double& discarded)
    {
        if(alpha.size()==1)
        {
            double zero=path.metric, one=path.metric;
            if(alpha[0]<0) zero-=alpha[0]; else one+=alpha[0];
            const bool take_one=!frozen[start] && one<zero;
            if(!frozen[start]) discarded=std::min(discarded,take_one ? zero : one);
            path.metric=take_one ? one : zero;
            path.u[start]=beta[0]=static_cast<Bit>(take_one);
            return;
        }
        const auto half=alpha.size()/2;
        auto child=scratch.first(half);
        auto deeper=scratch.subspan(half);
        for(std::size_t i=0;i<half;++i)
        {
            const double a=alpha[i], b=alpha[i+half];
            child[i]=(a*b>=0 ? 1.0 : -1.0)*std::min(std::abs(a),std::abs(b));
        }
        scalar_visit(child,deeper,beta.first(half),path,frozen,start,discarded);
        for(std::size_t i=0;i<half;++i)
            child[i]=alpha[i+half]+(1.0-2.0*beta[i])*alpha[i];
        scalar_visit(child,deeper,beta.subspan(half),path,frozen,start+half,discarded);
        for(std::size_t i=0;i<half;++i) beta[i]^=beta[i+half];
    }

    static AdaptiveDecision decode_decision(const std::vector<double>& llrs,
        const std::vector<bool>& frozen,std::size_t list_size,std::size_t crc_width,
        std::uint32_t polynomial,std::size_t narrow_width,bool shortcuts,bool scalar)
    {
        if(narrow_width==0) throw std::invalid_argument("narrow_width must be positive");
        if(auto hit=try_frozen_prefix(llrs,frozen,list_size,crc_width,polynomial,4))
            return {std::move(hit->path),DecisionRoute::FrozenCertificate};
        const double infinity=std::numeric_limits<double>::infinity();
        double discarded=infinity;
        const auto w=std::min(list_size,narrow_width);
        std::size_t skips=0;
        DecoderPath pick;
        if(w==1 && scalar)
        {
            pick.u.resize(llrs.size());
            std::vector<Bit> beta(llrs.size());
            std::vector<double> scratch(llrs.size()-1);
            scalar_visit(llrs,scratch,beta,pick,frozen,0,discarded);
        }
        else
        {
            auto narrow=tree_decode(llrs,frozen,w,infinity,discarded,shortcuts);
            skips=narrow.stats.certified_subtrees;
            pick=select_crc_path(narrow.paths,frozen,crc_width,polynomial);
        }
        const bool valid=crc_ok(extract_information(pick.u,frozen),crc_width,polynomial);
        if(w==list_size) return {std::move(pick),DecisionRoute::FullList,skips};
        if(valid)
        {
            if(pick.metric<discarded) return {std::move(pick),DecisionRoute::NarrowCertificate,skips};
            // A narrower beam need not be contained in a wider one. Replay
            // every path at or below this ceiling with the target width.
            auto replay=tree_decode(llrs,frozen,list_size,pick.metric,discarded,shortcuts);
            skips+=replay.stats.certified_subtrees;
            for(auto& path : replay.paths)
                if(crc_ok(extract_information(path.u,frozen),crc_width,polynomial))
                    return {std::move(path),DecisionRoute::ThresholdReplay,skips};
        }
        auto full=tree_decode(llrs,frozen,list_size,infinity,discarded,shortcuts);
        return {select_crc_path(full.paths,frozen,crc_width,polynomial),DecisionRoute::FullList,
                skips+full.stats.certified_subtrees};
    }

    AdaptiveDecision adaptive_ca_decode(const std::vector<double>& llrs,
        const std::vector<bool>& frozen,std::size_t l,std::size_t crc,
        std::uint32_t poly,std::size_t w)
    {
        return decode_decision(llrs,frozen,l,crc,poly,w,false,false);
    }

    AdaptiveDecision subtree_ca_decode(const std::vector<double>& llrs,
        const std::vector<bool>& frozen,std::size_t l,std::size_t crc,
        std::uint32_t poly,std::size_t w)
    {
        return decode_decision(llrs,frozen,l,crc,poly,w,true,true);
    }

    AdaptiveDecision scalar_pilot_ca_decode(const std::vector<double>& llrs,
        const std::vector<bool>& frozen,std::size_t l,std::size_t crc,std::uint32_t poly)
    {
        return decode_decision(llrs,frozen,l,crc,poly,1,false,true);
    }
}
