module PairwiseComparisons

    using StatsBase
    using Distributed

    using ..FileHandling: load_milk_binaries

    export euclidean_distance,
           squared_ward_cost,
           cost_matrix,
           nj_sums,
           center_inputs,
           compute_q_cost,
           nj_nearest,
           percentile_threshold,
           determine_percentile_threshold

    function euclidean_distance(vec_i,vec_j)
        return sqrt(sum(abs2,vec_i .- vec_j))
    end

    function squared_distance(M,i,j)
        s = 0.0
        @inbounds @simd for x in axes(M,1)
            s += (M[x,i]-M[x,j])^2
        end
        return s
    end

    """ Factor of 2 makes the cost equal d when merging two singletons
    """
    function squared_ward_cost(d,n_i,n_j)
        return 2*(n_i*n_j)/(n_i+n_j)*d
    end

    """
    Ward or average cost matrix from centroids X, sizes and spreads (spread = mean squared distance of a group's cells to its
    centroid, 0 for a single cell); d = squared centroid distance
        ward:    squared Ward merge cost = 2*n_i*n_j/(n_i+n_j)*d
        average: mean squared distance over all cell pairs between groups i and j (UPGMA on d^2) = d + spread_i + spread_j
    """
    function cost_matrix(linkage,X,sizes,spreads)
        M = stack(X)
        n = size(M,2)
        C = zeros(Float32,n,n)
        for j in 2:n
            for i in 1:j-1
                d = squared_distance(M,i,j)
                if isnan(d)
                    error("NaN distance between objects $(i) and $(j)")
                end
                c = linkage == "ward" ? squared_ward_cost(d,sizes[i],sizes[j]) : d + spreads[i] + spreads[j]
                C[i,j] = c
                C[j,i] = c
            end
        end
        return C
    end

    """
    NJ criterion on squared Euclidean centroid distances, in centroids only (no distance matrix). With r = the iteration's
    object count, mu = its mean centroid (each object counts once), a = spread - height and weight = 2/(r-2):
        Q[i,j] = ||c_i - c_j||^2 + a_i + a_j - (R_i + R_j)/(r-2)        R_i = sum of NJ distances from i to every other object
               = q[i,j] + (a term shared by all pairs)
        q[i,j] = -2*<c_i - mu, c_j - mu> - weight*(||c_i - mu||^2 + ||c_j - mu||^2)
    q picks the same pair as Q; MILK thresholds q, whose scale does not shift as a partition merges
        X_centered: columns c - mu (see center_inputs); sq_norms: their squared norms
    """
    function compute_q_cost(X_centered,i,j,sq_norms,weight)
        s = 0.0
        @inbounds @simd for x in axes(X_centered,1)
            s += X_centered[x,i]*X_centered[x,j]
        end
        return -2*s - weight*(sq_norms[i]+sq_norms[j])
    end

    """
    r = object count and centroid_sum = sum of centroids of the whole iteration (global_sums; nothing: X is the whole iteration)
    """
    function nj_sums(X,global_sums)
        if isnothing(global_sums)
            return (length(X),sum(X))
        else
            return (global_sums["r"],Float64.(global_sums["centroid_sum"]))
        end
    end

    """
    Centroids as columns centered on mu = centroid_sum/r, their squared norms and norms
    """
    function center_inputs(X,r,centroid_sum)
        X_centered = stack(X) .- centroid_sum ./ r
        sq_norms = [sum(abs2,view(X_centered,:,k)) for k in axes(X_centered,2)]
        return X_centered,sq_norms,sqrt.(sq_norms)
    end

    """
    Nearest partner of i among candidates with q below min_q (partner: the best partner so far, 0 = none). Candidates are
    sorted by |c - mu|, largest first, and the scan stops at the Cauchy-Schwarz bound
        q[i,v] >= -2*|c_i - mu|*|c_v - mu| - weight*(|c_i - mu|^2 + |c_v - mu|^2), which only rises as |c_v - mu| falls
    tolerance: relative margin on the bound so rounding never cuts off the true minimum
    """
    function nj_nearest(i,candidates,X_centered,sq_norms,norms,weight,min_q;partner=0,tolerance=1e-12)
        for v in candidates
            if -2*norms[i]*norms[v]*(1+tolerance) - weight*(sq_norms[i]+sq_norms[v]) >= min_q
                break
            end
            if v == i
                continue
            end
            q = compute_q_cost(X_centered,i,v,sq_norms,weight)
            if q < min_q
                min_q = q
                partner = v
            end
        end
        return partner,min_q
    end

    """
    Smallest q over all pairs of order (sorted by |c - mu|, largest first)
        u's best possible q with a later (smaller) partner is -(2+2*weight)*|c_u - mu|^2, so the scan stops once that reaches the best q
    """
    function nj_smallest_q(order,X_centered,sq_norms,norms,weight;tolerance=1e-12)
        min_q = Inf
        for (x,u) in enumerate(order)
            if -(2+2*weight)*sq_norms[u]*(1+tolerance) >= min_q
                break
            end
            _,min_q = nj_nearest(u,view(order,x+1:length(order)),X_centered,sq_norms,norms,weight,min_q;tolerance=tolerance)
        end
        return min_q
    end

    function upper_triangle_percentile(C,p)
        n = size(C,1)
        return percentile([C[i,j] for j in 2:n for i in 1:j-1],p)
    end

    """
    NJ threshold = percentile p of q over all pairs
        same arithmetic as the grouping (compute_q_cost), so the threshold is never below the smallest q and that pair always merges
        p = 0: the smallest q by the pruned search (see nj_smallest_q)
        r <= 2: the last two objects of the whole tree, whose Q is undefined; threshold = their NJ distance
    """
    function nj_threshold(X,spreads,heights,p,global_sums)
        r,centroid_sum = nj_sums(X,global_sums)
        if r <= 2
            return sum(abs2,X[1] .- X[2]) + (spreads[1]+spreads[2]) - (heights[1]+heights[2])
        end
        weight = 2/(r-2)
        X_centered,sq_norms,norms = center_inputs(X,r,centroid_sum)
        if p == 0
            return nj_smallest_q(sortperm(norms,rev=true),X_centered,sq_norms,norms,weight)
        end
        n = length(X)
        return percentile([compute_q_cost(X_centered,i,j,sq_norms,weight) for j in 2:n for i in 1:j-1],p)
    end

    """
    ward, average: sqrt of percentile p of the cost matrix C (the scale of the recorded merge costs)
    nj:            percentile p of q (see nj_threshold); C unused
    """
    function percentile_threshold(linkage,C,X,spreads,heights,p,global_sums)
        if linkage == "nj"
            return nj_threshold(X,spreads,heights,p,global_sums)
        end
        return sqrt(upper_triangle_percentile(C,p))
    end

    function partition_threshold(input_path,linkage,p,global_sums)
        data_dict,info_dict = load_milk_binaries(input_path)
        if length(data_dict) < 2
            return nothing
        end
        ids = sort!(collect(keys(data_dict)))
        X = [Float64.(data_dict[id]) for id in ids]
        sizes = [info_dict.size[id] for id in ids]
        spreads = [info_dict.spread[id] for id in ids]
        heights = [info_dict.height[id] for id in ids]
        C = linkage == "nj" ? nothing : cost_matrix(linkage,X,sizes,spreads)
        return percentile_threshold(linkage,C,X,spreads,heights,p,global_sums)
    end

    function determine_percentile_threshold(pathlist,invariant_args,p;global_sums=nothing,summary=mean)
        thresholds = pmap(path -> partition_threshold(path,invariant_args["linkage"],p,global_sums),pathlist)
        filtered_thresholds = filter(!isnothing,thresholds)
        if isempty(filtered_thresholds)
            error("Unable to compute threshold due to all partitions having too few objects.")
        end
        GC.gc()
        return summary(filtered_thresholds)
    end
end