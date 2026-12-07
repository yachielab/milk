module Linkage

    using StatsBase
    using LinearAlgebra

    export upper_triangle_percentile,
           threshold_bound_kmedoids,
           centroid_linkage_costs,
           centroid_linkage_groups

    """
    Objects that can group with at least one other: some j with C[i,j] <= threshold.
    Every other object can only ever be a singleton, so each linkage skips them:
        medoid: nothing is within its reach and it is within nobody's reach
        ward/average: reducible linkages, so merging other groups never lowers its costs
    With a low threshold this removes most objects of a partition.
    """
    function identify_connected_objects(C,threshold)
        n = size(C,1)
        connected_list = falses(n)
        @inbounds for j in 1:n
            for i in 1:n
                if isnan(C[i,j])
                    error("NaN distance between objects $(i) and $(j)")
                end
                if (i != j) && (C[i,j] <= threshold)
                    connected_list[i] = true
                    connected_list[j] = true
                end
            end
        end
        return connected_list
    end

    """
    Lance-Williams formula, Ward linkage: squared merge cost update so you don't have to recompute cost
        matrix every time a group merge occurs (https://en.wikipedia.org/wiki/Ward%27s_method)
        c refers to squared pairwise (merge) cost
        n refers to group size
    """
    function ward_cost_update(c_ik,c_jk,c_ij,n_i,n_j,n_k)
        N = n_i+n_j+n_k
        a_i = (n_i+n_k)/N
        a_j = (n_j+n_k)/N
        b = n_k/N
        return max(a_i*c_ik+a_j*c_jk-b*c_ij,0) # clamp for floating errors 
    end

    """
    Squared Ward merge cost (i.e., distance) from squared centroid distance d
    Factor of 2 makes the cost equal d when merging two singletons (matches scipy)
    """
    function squared_ward_cost(d,n_i,n_j)
        a = 2*(n_i*n_j)/(n_i+n_j)
        return a*d
    end

    """
    Percentile p over the upper triangle of a square matrix (each pair once, diagonal excluded)
    """
    function upper_triangle_percentile(C,p)
        n = size(C,1)
        return percentile([C[i,j] for j in 2:n for i in 1:j-1],p)
    end

    function ward_percentile_threshold(C,p)
        return sqrt(upper_triangle_percentile(C,p))
    end

    function compute_ward_cost_matrix(D,groupsizes)
        n = size(D,1)
        C = zeros(Float32,n,n)
        for (i,j) in ((i,j) for j in 2:n for i in 1:j-1)
            c = squared_ward_cost(D[i,j]^2,groupsizes[i],groupsizes[j])
            C[i,j] = c
            C[j,i] = c
        end
        return C
    end

    """
    Average linkage on squared Euclidean distance (UPGMA on d^2):
        cost(i,j) = mean squared distance over all cell pairs between groups i and j
                  = squared centroid distance + spread_i + spread_j
    spread = mean squared distance of a group's cells to its centroid (0 for a single cell)
    """
    function compute_average_cost_matrix(D,spreads)
        n = size(D,1)
        C = zeros(Float32,n,n)
        for j in 2:n
            for i in 1:j-1
                c = D[i,j]^2 + spreads[i] + spreads[j]
                C[i,j] = c
                C[j,i] = c
            end
        end
        return C
    end

    """
    NJ on squared Euclidean centroid distances, in centroids only (no distance matrix). With a = spread - height,
    mu = centroid_sum/r (global centroid, each object counts once) and kappa = 2/(r-2):
        Q[i,j] = ||c_i - c_j||^2 + a_i + a_j - (R_i + R_j)/(r-2) = q[i,j] + (a term shared by all pairs)
        q[i,j] = -2*<c_i - mu, c_j - mu> - kappa*(||c_i - mu||^2 + ||c_j - mu||^2)
    q picks the same pair as Q; MILK thresholds q, whose scale does not shift as a partition merges
        centered: columns c - mu; sq_norms: their squared norms
    """
    function nj_shifted_q(centered,i,j,sq_norms,kappa)
        s = 0.0
        @inbounds @simd for x in axes(centered,1)
            s += centered[x,i]*centered[x,j]
        end
        return -2*s - kappa*(sq_norms[i]+sq_norms[j])
    end

    function nj_centered(X,r,centroid_sum)
        centered = stack(X) .- centroid_sum ./ r
        sq_norms = [sum(abs2,view(centered,:,k)) for k in axes(centered,2)]
        return centered,sq_norms,sqrt.(sq_norms)
    end

    """
    Nearest partner of i among candidates with q below min_q (start: partner j, 0 = none). Candidates are sorted by |c - mu|,
    largest first, and the scan stops at the Cauchy-Schwarz bound
        q[i,v] >= -2*|c_i - mu|*|c_v - mu| - kappa*(|c_i - mu|^2 + |c_v - mu|^2), which only rises as |c_v - mu| falls
    (1+1e-12: rounding margin so the bound never cuts off the true minimum)
    """
    function nj_nearest_partner(i,candidates,centered,sq_norms,norms,kappa,min_q,j)
        for v in candidates
            if -2*norms[i]*norms[v]*(1+1e-12) - kappa*(sq_norms[i]+sq_norms[v]) >= min_q
                break
            end
            q = v == i ? Inf : nj_shifted_q(centered,i,v,sq_norms,kappa)
            if q < min_q
                min_q = q
                j = v
            end
        end
        return j,min_q
    end

    """
    Pair with the smallest q below min_q among order (sorted by |c - mu|, largest first); i = j = 0 if none
        u's best possible q with a later (smaller) partner is -(2+2*kappa)*|c_u - mu|^2, so the scan stops once that reaches min_q
    """
    function nj_closest_pair(order,centered,sq_norms,norms,kappa,min_q)
        i = 0
        j = 0
        for (x,u) in enumerate(order)
            if -(2+2*kappa)*sq_norms[u]*(1+1e-12) >= min_q
                break
            end
            v,min_q = nj_nearest_partner(u,view(order,x+1:length(order)),centered,sq_norms,norms,kappa,min_q,0)
            if v != 0
                i,j = u,v
            end
        end
        return i,j,min_q
    end

    """
    NJ threshold = percentile p of q over all pairs
        p = 0: the smallest q, by the same search and arithmetic as the grouping, so that pair always merges
        p > 0: from inner products, one block of columns at a time (no n x n matrix)
        r <= 2: the last two objects of the whole tree, whose Q is undefined; threshold = their NJ distance
    """
    function nj_percentile_threshold(X,spreads,heights,r,centroid_sum,p)
        n = length(X)
        if r <= 2
            return sum(abs2,X[1] .- X[2]) + (spreads[1]+spreads[2]) - (heights[1]+heights[2])
        end
        kappa = 2/(r-2)
        centered,sq_norms,norms = nj_centered(X,r,centroid_sum)
        if p == 0
            return nj_closest_pair(sortperm(norms,rev=true),centered,sq_norms,norms,kappa,Inf)[3]
        end
        q_values = sizehint!(Float64[],div(n*(n-1),2))
        for block in Iterators.partition(2:n,1024)
            G = transpose(centered)*view(centered,:,block)
            for (y,j) in enumerate(block), i in 1:j-1
                push!(q_values,-2*G[i,y] - kappa*(sq_norms[i]+sq_norms[j]))
            end
        end
        return percentile(q_values,p)
    end

    """
    Lance-Williams update for average linkage: cost to a merged group is the size-weighted
    mean of the costs to its two parts (c_ij and n_k unused; same signature as ward_cost_update)
    """
    function average_cost_update(c_ik,c_jk,c_ij,n_i,n_j,n_k)
        return (n_i*c_ik + n_j*c_jk)/(n_i+n_j)
    end

    """
    Costs of one set of objects for a centroid linkage, and the threshold if none is given (threshold = nothing)
        ward:    C = squared Ward merge cost; threshold = sqrt of percentile p of C
        average: C = mean squared distance between the cells of two objects (UPGMA); threshold = sqrt of percentile p of C
        nj:      no C (D = nothing); r = the iteration's object count, centroid_sum = sum of its centroids, from global_sums
                 (global_sums = nothing: this set is the whole iteration, so they are computed here); threshold = percentile p of q
    D: Euclidean centroid distances; X: centroids (Float64); sizes, spreads, heights: per object
    returns C, r, centroid_sum, threshold (C is nothing for nj; r and centroid_sum are nothing except for nj)
    """
    function centroid_linkage_costs(linkage,D,X,sizes,spreads,heights,threshold,p,global_sums)
        C = nothing
        r = nothing
        centroid_sum = nothing
        if linkage == "ward"
            C = compute_ward_cost_matrix(D,sizes)
        elseif linkage == "average"
            C = compute_average_cost_matrix(D,spreads)
        elseif isnothing(global_sums)
            r = length(X)
            centroid_sum = sum(X)
        else
            r = global_sums["r"]
            centroid_sum = Float64.(global_sums["centroid_sum"])
        end
        if isnothing(threshold)
            threshold = linkage == "nj" ? nj_percentile_threshold(X,spreads,heights,r,centroid_sum,p) : ward_percentile_threshold(C,p)
        end
        return C,r,centroid_sum,threshold
    end

    """
    One group's merges, numbered locally (as in a scipy linkage matrix):
        children 1..m are the group's members in order, m+k is the group's k-th merge; the last merge is the group itself
        input:  (parent, child_a, child_b, cost, branch_a, branch_b) with partition-wide node ids
                (1..n = input objects, which are also the members' indices; n+1.. = merges)
        output: (child_a, child_b, cost, branch_a, branch_b)
    """
    function local_merges(group,group_merges)
        m = length(group)
        local_ids = Dict(node => x for (x,node) in enumerate(group))
        merges = Tuple[]
        for (k,merge) in enumerate(group_merges)
            parent,child_a,child_b,cost,branch_a,branch_b = merge
            local_ids[parent] = m + k
            push!(merges,(local_ids[child_a],local_ids[child_b],cost,branch_a,branch_b))
        end
        return merges
    end

    #=
    Returns the groups and, per group, its merges in order (child_a, child_b, cost, nothing, nothing; see local_merges)
        cost = sqrt of the squared merge cost (the threshold's scale); ward/average have no branch lengths
    =#
    function greedy_merge_groups(C,threshold,groupsizes;update=ward_cost_update)
        n = size(C,1)
        if n < 2
            return [[1]],[Tuple[]]
        end

        # tolerance: sqrt/square rounding of Float32 can land just below the cost it came from, blocking the final merge
        max_cost = threshold^2*(1+1f-5)

        sizes = copy(groupsizes)
        groups_dict = Dict(i => [i] for i in 1:n)
        node_ids = collect(1:n) # tree node id currently held by each matrix slot
        merges_dict = Dict(i => Tuple[] for i in 1:n) # (parent, child_a, child_b, cost, branch_a, branch_b), partition-wide node ids
        n_merges = 0
        active_groups = Set(findall(identify_connected_objects(C,max_cost)))

        #=
        Nearest-neighbor chain: avoids searching the matrix for the global cheapest pair after every merge
            - chain of groups, each the cheapest partner of the one before: C(g_1,g_2) > C(g_2,g_3) > ...
            - push a partner only if its cost is below threshold
            - merge and pop g_end and g_penultimate when they are mutually cheapest
            - retire g_end if its cheapest cost > threshold (only possible when the chain is [g_end])
        =#
        chain = Int[] # stack-like behavior
        while length(active_groups) > 1

            if isempty(chain)
                push!(chain,first(active_groups))
            end

            i = chain[end]
            previous = length(chain) >= 2 ? chain[end-1] : nothing

            j = previous
            min_cost = isnothing(previous) ? Inf32 : C[i,j]

            for k in active_groups
                if k == i
                    continue
                end
                if C[k,i] < min_cost
                    j = k
                    min_cost = C[k,i]
                end
            end

            if min_cost > max_cost
                pop!(chain) # last element
                delete!(active_groups,i)
                continue
            elseif j != previous
                push!(chain,j)
                continue
            end

            # MERGE found: i and j are mutually cheapest partners
            pop!(chain)
            pop!(chain)

            n_i = sizes[i]
            n_j = sizes[j]
            N = n_i+n_j
            c_ij = C[i,j]
            for k in active_groups
                if k == i || k == j
                    continue
                end
                c_update = update(C[i,k],C[j,k],c_ij,n_i,n_j,sizes[k])
                C[i,k] = c_update
                C[k,i] = c_update
            end

            # record the merge (cost on the threshold's scale); the new node takes slot i, slot j is removed (merging j into i is arbitrary)
            n_merges += 1
            append!(merges_dict[i],merges_dict[j])
            push!(merges_dict[i],(n + n_merges,node_ids[i],node_ids[j],sqrt(c_ij),nothing,nothing))
            node_ids[i] = n + n_merges
            sizes[i] = N
            append!(groups_dict[i],groups_dict[j])
            pop!(groups_dict,j)
            delete!(merges_dict,j)
            delete!(active_groups,j)
        end

        groups = Vector{Vector{Int}}()
        merges = Vector{Vector{Tuple}}()
        for slot in keys(groups_dict)
            push!(groups,groups_dict[slot])
            push!(merges,local_merges(groups_dict[slot],merges_dict[slot]))
        end
        return groups,merges
    end

function _soft_kernel_density(D,sizes,threshold)
        n = size(D,1)
        bandwidth = threshold > 0 ? threshold : eps(Float64)
        density_vec = Vector{Float64}(undef,n)
        for j in 1:n
            kernels = exp.(-0.5 .* (view(D,:,j) ./ bandwidth).^2)
            density_vec[j] = sum(sizes .* kernels)
        end
        return density_vec
    end

    function _determine_weighted_medoid(D,sizes,members,density_vec)
        candidate_costs = Vector{Float64}(undef,length(members))
        for (k,candidate) in enumerate(members)
            candidate_costs[k] = sum(sizes[i]*D[i,candidate] for i in members)
        end
        min_cost = minimum(candidate_costs)
        tolerance = 1e-6*max(min_cost,1e-12)
        tied_candidates = members[candidate_costs .<= min_cost + tolerance]
        return tied_candidates[argmax(density_vec[tied_candidates])]
    end

    function threshold_bound_kmedoids(D,sizes,threshold;max_iter=10)
        n = size(D,1)

        start_time = time()

        # soft-kernel density ordering of cells (most->least dense)
        density_vec = _soft_kernel_density(D,sizes,threshold)
        ordered_indices = sortperm(density_vec,rev=true,alg=MergeSort)

        connected_list = identify_connected_objects(D,threshold)
        connected_indices = findall(connected_list)
        ordered_indices = [i for i in ordered_indices if connected_list[i]] # same density order
    
        # key: medoid index; value: vector of member indices
        medoid_dict = Dict{Int,Vector{Int}}()

        n_iterations = 0
        for iter in 1:max_iter
            n_iterations = iter

            updated_medoid_dict = Dict{Int,Vector{Int}}(medoid => Int[] for medoid in keys(medoid_dict))
            update_flag = false
            for i in ordered_indices
                if all(D[i,medoid] > threshold for medoid in keys(updated_medoid_dict))
                    updated_medoid_dict[i] = Int[]
                    update_flag = true
                end
            end
    
            for i in connected_indices
                if haskey(updated_medoid_dict,i)
                    push!(updated_medoid_dict[i],i)
                    continue
                end
                nearest_medoid = 0 # invalid index
                nearest_dist = Inf32
                for medoid in keys(updated_medoid_dict)
                    if D[i,medoid] <= threshold && D[i,medoid] < nearest_dist
                        nearest_medoid = medoid
                        nearest_dist = D[i,medoid]
                    end
                end
                nearest_medoid == 0 && error("object $i has no medoid within threshold (NaN distance?)")
                push!(updated_medoid_dict[nearest_medoid],i)
            end

            if (!update_flag && updated_medoid_dict == medoid_dict) || iter == max_iter
                medoid_dict = updated_medoid_dict
                break
            end

            medoid_dict = Dict{Int,Vector{Int}}()
            for (medoid,members) in updated_medoid_dict
                optimized_medoid = _determine_weighted_medoid(D,sizes,members,density_vec)
                medoid_dict[optimized_medoid] = members
            end
        end
        for (i,connected_flag) in enumerate(connected_list)
            if !connected_flag
                medoid_dict[i] = [i]
            end
        end
        elapsed_time = round(time()-start_time,digits=2)
        converged = n_iterations < max_iter
        # @info "\tkmedoids: $(n-length(connected_indices)) isolated, $(length(connected_indices)) grouped over $(n_iterations) iterations ($(converged ? "converged" : "hit max_iter")); $(length(medoid_dict)) medoids, $(n) objects; $(elapsed_time)s"
        return medoid_dict
    end

    """
    Per-slot NJ state: M (column k = centroid held by slot k), sizes, heights, a = spread - height, tree node ids,
    members and merges (parent, child_a, child_b, cost, branch_a, branch_b; partition-wide node ids)
    """
    function nj_state(X,groupsizes,spreads,heights)
        n = length(X)
        return stack(X),Float64.(groupsizes),Float64.(heights),Float64.(spreads) .- heights,collect(1:n),
               Dict(i => [i] for i in 1:n),Dict(i => Tuple[] for i in 1:n)
    end

    """
    UNJ join of slots i and j (the new node takes slot i), given q and the r and |c - mu|^2 it was computed with:
        branch_i        = pair distance/2 + (R_i - R_j)/(2*(r-2)), R_i - R_j = r*(|c_i - mu|^2 - |c_j - mu|^2) + (r-2)*(a_i - a_j)
        merged centroid = w_i*c_i + w_j*c_j (w = share of cells)
        merged a        = w_i*(a_i - branch_i) + w_j*(a_j - branch_j) + w_i*w_j*|c_i - c_j|^2 (exact: same as updating the NJ distances)
    r <= 2: the last two objects of the whole tree; cost = their NJ distance, branches split evenly
    returns the number of merges so far
    """
    function nj_join!(i,j,q,r,M,sq_norms,sizes,heights,residuals,node_ids,groups_dict,merges_dict,n_merges)
        pair_sq_distance = sum(abs2,view(M,:,i) .- view(M,:,j))
        pair_distance = max(pair_sq_distance + residuals[i] + residuals[j],0.0) # negative values (rare, after heights are subtracted) become 0
        if r > 2
            row_sum_diff = r*(sq_norms[i]-sq_norms[j]) + (r-2)*(residuals[i]-residuals[j])
            branch_i = clamp(pair_distance/2 + row_sum_diff/(2*(r-2)),0.0,pair_distance)
        else
            q = pair_sq_distance + residuals[i] + residuals[j]
            branch_i = pair_distance/2
        end
        branch_j = pair_distance - branch_i
        w_i = sizes[i]/(sizes[i]+sizes[j])
        w_j = sizes[j]/(sizes[i]+sizes[j])

        residuals[i] = w_i*(residuals[i]-branch_i) + w_j*(residuals[j]-branch_j) + w_i*w_j*pair_sq_distance
        heights[i] = w_i*(heights[i]+branch_i) + w_j*(heights[j]+branch_j)
        sizes[i] += sizes[j]
        M[:,i] .= w_i .* view(M,:,i) .+ w_j .* view(M,:,j)

        n_merges += 1
        n = length(node_ids)
        append!(merges_dict[i],pop!(merges_dict,j))
        push!(merges_dict[i],(n + n_merges,node_ids[i],node_ids[j],q,branch_i,branch_j))
        append!(groups_dict[i],pop!(groups_dict,j))
        node_ids[i] = n + n_merges
        return n_merges
    end

    """
    NJ for a set that is the whole iteration (direct execution): exact sequential NJ (UNJ). Each step joins the pair with the
    smallest q at or below threshold, then mu, kappa and r are updated
    returns per group: member indices, merges in order (child_a, child_b, cost = q, branch_a, branch_b; see local_merges), height
    """
    function nj_groups(X,r,centroid_sum,threshold,groupsizes,spreads,heights)
        M,sizes,heights,residuals,node_ids,groups_dict,merges_dict = nj_state(X,groupsizes,spreads,heights)
        centroid_sum = copy(centroid_sum)
        centered = similar(M)
        sq_norms = zeros(length(X))
        norms = zeros(length(X))
        active_groups = collect(eachindex(X))
        n_merges = 0
        while length(active_groups) > 1
            if r > 2
                centered .= M .- centroid_sum ./ r
                for k in active_groups
                    sq_norms[k] = sum(abs2,view(centered,:,k))
                    norms[k] = sqrt(sq_norms[k])
                end
                order = active_groups[sortperm(norms[active_groups],rev=true)]
                i,j,q = nj_closest_pair(order,centered,sq_norms,norms,2/(r-2),nextfloat(threshold))
                if i == 0 # no pair at or below threshold
                    break
                end
            else
                i,j = active_groups
                q = NaN # set in nj_join!
            end
            centroid_sum .-= view(M,:,i) .+ view(M,:,j)
            n_merges = nj_join!(i,j,q,r,M,sq_norms,sizes,heights,residuals,node_ids,groups_dict,merges_dict,n_merges)
            centroid_sum .+= view(M,:,i)
            deleteat!(active_groups,findfirst(isequal(j),active_groups))
            r -= 1
        end
        slots = collect(keys(groups_dict))
        return [groups_dict[s] for s in slots],[local_merges(groups_dict[s],merges_dict[s]) for s in slots],heights[slots]
    end

    """
    NJ for one partition of a partitioned iteration: mu, kappa and r stay at the iteration's values (the same in every
    partition), which makes q reducible
        q(u,k) = w_i*q(i,k) + w_j*q(j,k) + kappa*w_i*w_j*|c_i - c_j|^2 >= min(q(i,k),q(j,k))
    so the nearest-neighbor chain (see greedy_merge_groups) finds the same merges as always joining the smallest q;
    an object with no partner at or below threshold stays a singleton group
    returns per group: member indices, merges in order (child_a, child_b, cost = q, branch_a, branch_b; see local_merges), height
    """
    function nj_chain_groups(X,r,centroid_sum,threshold,groupsizes,spreads,heights)
        M,sizes,heights,residuals,node_ids,groups_dict,merges_dict = nj_state(X,groupsizes,spreads,heights)
        mu = centroid_sum ./ r
        kappa = 2/(r-2)
        centered,sq_norms,norms = nj_centered(X,r,centroid_sum)
        active_groups = sortperm(norms,rev=true) # kept sorted by |c - mu|, largest first
        n_merges = 0
        chain = Int[]
        while length(active_groups) > 1
            if isempty(chain)
                push!(chain,active_groups[1])
            end
            i = chain[end]
            previous = length(chain) >= 2 ? chain[end-1] : 0
            q = previous == 0 ? nextfloat(threshold) : nj_shifted_q(centered,i,previous,sq_norms,kappa)
            j,q = nj_nearest_partner(i,active_groups,centered,sq_norms,norms,kappa,q,previous)
            if j == 0 # no partner at or below threshold (only possible when the chain is [i])
                pop!(chain)
                deleteat!(active_groups,findfirst(isequal(i),active_groups))
                continue
            elseif j != previous
                push!(chain,j)
                continue
            end

            # i and j are mutually nearest partners
            pop!(chain)
            pop!(chain)
            n_merges = nj_join!(i,j,q,r,M,sq_norms,sizes,heights,residuals,node_ids,groups_dict,merges_dict,n_merges)
            centered[:,i] .= view(M,:,i) .- mu
            sq_norms[i] = sum(abs2,view(centered,:,i))
            norms[i] = sqrt(sq_norms[i])
            filter!(k -> k != i && k != j,active_groups)
            insert!(active_groups,searchsortedfirst(norms[active_groups],norms[i],rev=true),i)
        end
        slots = collect(keys(groups_dict))
        return [groups_dict[s] for s in slots],[local_merges(groups_dict[s],merges_dict[s]) for s in slots],heights[slots]
    end

    """
    Groups of one set of objects for a centroid linkage, from centroid_linkage_costs
        nj: exact NJ when the set is the whole iteration (r = its size: direct execution), frozen-q chain when partitioned
    returns per group: member indices, merges (see local_merges), height (nj; 0 otherwise)
    """
    function centroid_linkage_groups(linkage,C,X,r,centroid_sum,threshold,sizes,spreads,heights)
        if linkage == "nj"
            return r == length(X) ? nj_groups(X,r,centroid_sum,threshold,sizes,spreads,heights) : nj_chain_groups(X,r,centroid_sum,threshold,sizes,spreads,heights)
        end
        update = linkage == "ward" ? ward_cost_update : average_cost_update
        groups,merges = greedy_merge_groups(C,threshold,sizes;update=update)
        return groups,merges,zeros(length(groups))
    end
end