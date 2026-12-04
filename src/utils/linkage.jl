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
    NJ distance on squared Euclidean centroid distances D:
        C[i,j] = D[i,j]^2 + (spread_i - height_i) + (spread_j - height_j)
               = mean squared distance between the cells of i and j, minus branch length already used inside each
    """
    function compute_nj_distance_matrix(D,spreads,heights)
        n = size(D,1)
        C = zeros(Float64,n,n)
        for j in 2:n
            for i in 1:j-1
                c = D[i,j]^2 + (spreads[i]+spreads[j]) - (heights[i]+heights[j])
                C[i,j] = c
                C[j,i] = c
            end
        end
        return C
    end

    """
    Global NJ row sums (net divergence) R_i = sum of C[i,j] over all objects of the iteration (j != i),
    from the iteration's global sums only:
        r                   = number of objects
        centroid_sum        = sum of object centroids
        sq_norm_sum         = sum of squared centroid norms
        residual_spread_sum = sum of (spread - height)
    R_i = r*||c_i - mu||^2 + dispersion + (r-2)*(spread_i - height_i) + residual_spread_sum
        mu = centroid_sum/r (unweighted: each object counts once)
        dispersion = sum of ||c - mu||^2 = sq_norm_sum - r*||mu||^2
    """
    function compute_divergences(X,spreads,heights,r,centroid_sum,sq_norm_sum,residual_spread_sum)
        mu = centroid_sum ./ r # global centroid
        dispersion = sq_norm_sum - r*dot(mu,mu) # global centroid dispersion
        return [r*sum(abs2,X[i] .- mu) + dispersion + (r-2)*(spreads[i]-heights[i]) + residual_spread_sum for i in eachindex(X)]
    end

    """
    NJ criterion Q[i,j] = C[i,j] - (R_i + R_j)/(r-2); threshold = percentile p of Q over all pairs
    """
    function nj_percentile_threshold(C,R,r,p)
        n = size(C,1)
        return percentile([C[i,j]-(R[i]+R[j])/(r-2) for j in 2:n for i in 1:j-1],p)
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
        nj:      C = NJ distance; R = row sums over the whole iteration, r = its object count, from global_sums
                 (global_sums = nothing: this set is the whole iteration, so they are computed here); threshold = percentile p of Q
    D: Euclidean centroid distances; X: centroids (Float64); sizes, spreads, heights: per object
    returns C, R, r, threshold (R and r are nothing except for nj)
    """
    function centroid_linkage_costs(linkage,D,X,sizes,spreads,heights,threshold,p,global_sums)
        R = nothing
        r = nothing
        if linkage == "ward"
            C = compute_ward_cost_matrix(D,sizes)
        elseif linkage == "average"
            C = compute_average_cost_matrix(D,spreads)
        else
            if isnothing(global_sums)
                r = length(X)
                centroid_sum = sum(X)
                sq_norm_sum = sum(sum(abs2,x) for x in X)
                residual_spread_sum = sum(spreads) - sum(heights)
            else
                r = global_sums["r"]
                centroid_sum = Float64.(global_sums["centroid_sum"])
                sq_norm_sum = global_sums["sq_norm_sum"]
                residual_spread_sum = global_sums["residual_spread_sum"]
            end
            C = compute_nj_distance_matrix(D,spreads,heights)
            R = compute_divergences(X,spreads,heights,r,centroid_sum,sq_norm_sum,residual_spread_sum)
        end
        if isnothing(threshold)
            threshold = linkage == "nj" ? nj_percentile_threshold(C,R,r,p) : ward_percentile_threshold(C,p)
        end
        return C,R,r,threshold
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
    UNJ reduction: NJ distance from the merged node (i+j) to another object k
        each child's distance to k, minus its own branch up to the merged node, weighted by its share of cells
    """
    function nj_distance_update(c_ik,c_jk,branch_i,branch_j,weight_i,weight_j)
        return weight_i*(c_ik-branch_i) + weight_j*(c_jk-branch_j)
    end

    """
    Row sum (net divergence) of the merged node (i+j): nj_distance_update summed over the r-2 other objects
        R_i - c_ij = i's distances to every object except j; its branch is subtracted once per other object
    """
    function nj_row_sum_update(R_i,R_j,c_ij,branch_i,branch_j,weight_i,weight_j,r)
        return weight_i*(R_i-c_ij-(r-2)*branch_i) + weight_j*(R_j-c_ij-(r-2)*branch_j)
    end

    """
    Sequential NJ (UNJ): join the pair with the smallest Q, update, repeat until the smallest Q > threshold
        C: NJ distance matrix
        R: global row sums (net divergence), r: global object count; both frozen at iteration start
        Q[i,j] = C[i,j] - (R[i] + R[j])/(r-2)
    returns per group: member indices, merges in order (child_a, child_b, cost = Q, branch_a, branch_b; see local_merges), height
    """
    function nj_groups(C,R,r,threshold,groupsizes,heights)
        n = size(C,1)
        C = copy(C)
        R = copy(R)
        sizes = Float64.(groupsizes)
        heights = Float64.(heights)

        node_ids = collect(1:n) # tree node id currently held by each matrix slot
        groups_dict = Dict(i => [i] for i in 1:n)
        merges_dict = Dict(i => Tuple[] for i in 1:n) # (parent, child_a, child_b, cost, branch_a, branch_b), partition-wide node ids
        active_groups = collect(1:n)
        n_merges = 0

        while length(active_groups) > 1

            # find the pair with the smallest Q
            if r > 2
                Q = C[active_groups,active_groups] .- (R[active_groups] .+ R[active_groups]') ./ (r-2)
                Q[diagind(Q)] .= Inf
                min_q,idx = findmin(Q)
                if min_q > threshold
                    break
                end
                i = active_groups[idx[1]]
                j = active_groups[idx[2]]
            else
                i,j = active_groups # last two objects of the whole tree
                min_q = C[i,j] # Q is undefined for the last two objects: cost = their NJ distance
            end

            # branch lengths from i and j up to the new node
            pair_distance = max(C[i,j],0.0) # negative values (rare, after heights are subtracted) become 0
            if r > 2
                branch_i = clamp(pair_distance/2 + (R[i]-R[j])/(2*(r-2)),0.0,pair_distance)
            else
                branch_i = pair_distance/2
            end
            branch_j = pair_distance - branch_i

            # each child's share of the new node, by cell count (UNJ)
            weight_i = sizes[i]/(sizes[i]+sizes[j])
            weight_j = sizes[j]/(sizes[i]+sizes[j])

            # row sum of the new node: computed first, since the loop below overwrites C[i,k]
            R_merged = nj_row_sum_update(R[i],R[j],C[i,j],branch_i,branch_j,weight_i,weight_j,r)

            # distance from the new node to every other object; update their row sums
            for k in active_groups
                if k == i || k == j
                    continue
                end
                C_merged = nj_distance_update(C[i,k],C[j,k],branch_i,branch_j,weight_i,weight_j)
                R[k] = R[k] - C[i,k] - C[j,k] + C_merged
                C[i,k] = C_merged
                C[k,i] = C_merged
            end

            # record the merge; the new node takes slot i, slot j is removed
            n_merges += 1
            append!(merges_dict[i],merges_dict[j])
            push!(merges_dict[i],(n + n_merges,node_ids[i],node_ids[j],min_q,branch_i,branch_j))
            append!(groups_dict[i],groups_dict[j])
            delete!(merges_dict,j)
            delete!(groups_dict,j)

            heights[i] = weight_i*(heights[i]+branch_i) + weight_j*(heights[j]+branch_j)
            sizes[i] = sizes[i] + sizes[j]
            R[i] = R_merged
            node_ids[i] = n + n_merges

            deleteat!(active_groups,findfirst(isequal(j),active_groups))
            r -= 1
        end

        groups = Vector{Vector{Int}}()
        merges = Vector{Vector{Tuple}}()
        group_heights = Float64[]
        for slot in keys(groups_dict)
            push!(groups,groups_dict[slot])
            push!(merges,local_merges(groups_dict[slot],merges_dict[slot]))
            push!(group_heights,heights[slot])
        end
        return groups,merges,group_heights
    end

    """
    Groups of one set of objects for a centroid linkage, from centroid_linkage_costs
    returns per group: member indices, merges (see local_merges), height (nj; 0 otherwise)
    """
    function centroid_linkage_groups(linkage,C,R,r,threshold,sizes,heights)
        if linkage == "nj"
            return nj_groups(C,R,r,threshold,sizes,heights)
        end
        update = linkage == "ward" ? ward_cost_update : average_cost_update
        groups,merges = greedy_merge_groups(C,threshold,sizes;update=update)
        return groups,merges,zeros(length(groups))
    end

end