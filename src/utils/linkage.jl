module Linkage

    using ..PairwiseComparisons: nj_sums,center_inputs,compute_q_cost,nj_nearest

    export grouping_process

    """
    Nearest-neighbor chain over the slots in active (merging while the cheapest cost is at or below threshold)
        nearest(i,previous): i's cheapest partner at or below threshold and its cost, preferring previous on ties
                             (previous = 0: none; returns partner 0 if there is no such partner)
        merge!(i,j,cost):    merges slot j into slot i and removes j from active
    - chain of slots, each the cheapest partner of the one before
    - merge and pop the last two when they are mutually cheapest
    - retire the last slot if it has no partner at or below threshold (only possible when the chain is [i]); it stays as it is
    """
    function nn_chain!(active,nearest,merge!)
        chain = Int[]
        while length(active) > 1
            if isempty(chain)
                push!(chain,active[1])
            end
            i = chain[end]
            previous = length(chain) >= 2 ? chain[end-1] : 0
            j,cost = nearest(i,previous)
            if j == 0
                pop!(chain)
                deleteat!(active,findfirst(isequal(i),active))
            elseif j != previous
                push!(chain,j)
            else
                pop!(chain)
                pop!(chain)
                merge!(i,j,cost)
            end
        end
    end

    """
    Per group (one per remaining slot): member indices, merges, height. Merges are renumbered locally as in a scipy linkage
    matrix: children 1..m are the group's members in order, m+k is its k-th merge (the last merge is the group itself);
    rows (child_a, child_b, cost, branch_a, branch_b)
    """
    function collect_groups(members_dict,records_dict,heights)
        slots = collect(keys(members_dict))
        groups = [members_dict[s] for s in slots]
        merges = Vector{Vector{Tuple}}()
        for s in slots
            m = length(members_dict[s])
            local_ids = Dict(node => x for (x,node) in enumerate(members_dict[s]))
            group_merges = Tuple[]
            for (k,(parent,child_a,child_b,cost,branch_a,branch_b)) in enumerate(records_dict[s])
                local_ids[parent] = m + k
                push!(group_merges,(local_ids[child_a],local_ids[child_b],cost,branch_a,branch_b))
            end
            push!(merges,group_merges)
        end
        return groups,merges,heights[slots]
    end

    """
    Lance-Williams update, Ward linkage: squared merge cost of k to the merged group i+j from the costs to i and j
    (https://en.wikipedia.org/wiki/Ward%27s_method); n = group sizes
    """
    function ward_update(c_ik,c_jk,c_ij,n_i,n_j,n_k)
        N = n_i+n_j+n_k
        a_i = (n_i+n_k)/N
        a_j = (n_j+n_k)/N
        b = n_k/N
        return max(a_i*c_ik+a_j*c_jk-b*c_ij,0) # clamp for floating errors 
    end

    """
    Lance-Williams update, average linkage: cost of k to the merged group i+j is the size-weighted mean of its costs
    to i and j (c_ij and n_k unused; same signature as ward_update)
    """
    function average_update(c_ik,c_jk,c_ij,n_i,n_j,n_k)
        return (n_i*c_ik + n_j*c_jk)/(n_i+n_j)
    end

    """
    Ward or average grouping on the cost matrix C (squared costs; threshold on the sqrt scale); after each merge C is
    updated by `update`. Recorded cost = sqrt of the squared merge cost (the threshold's scale)
    """
    function matrix_grouping(C,threshold,groupsizes,update)
        n = size(C,1)
        max_cost = threshold^2*(1+1f-5) # tolerance: sqrt/square rounding of Float32 can land just below the cost it came from
        sizes = copy(groupsizes)
        heights = zeros(n)
        members_dict = Dict(i => [i] for i in 1:n)
        records_dict = Dict(i => Tuple[] for i in 1:n)
        node_ids = collect(1:n) # tree node id currently held by each slot
        next_id = Ref(n)
        # objects with no partner at or below threshold can only stay singleton groups (reducible), so the chain skips them
        active = [i for i in 1:n if any(C[k,i] <= max_cost for k in 1:n if k != i)]

        function nearest(i,previous)
            j = previous
            min_cost = previous == 0 ? nextfloat(max_cost) : C[i,previous]
            for k in active
                if k != i && C[k,i] < min_cost
                    j = k
                    min_cost = C[k,i]
                end
            end
            return j,min_cost
        end

        function merge!(i,j,c_ij)
            for k in active
                if k != i && k != j
                    C[i,k] = C[k,i] = update(C[i,k],C[j,k],c_ij,sizes[i],sizes[j],sizes[k])
                end
            end
            next_id[] += 1
            append!(records_dict[i],pop!(records_dict,j))
            push!(records_dict[i],(next_id[],node_ids[i],node_ids[j],sqrt(c_ij),nothing,nothing))
            append!(members_dict[i],pop!(members_dict,j))
            node_ids[i] = next_id[]
            sizes[i] += sizes[j]
            deleteat!(active,findfirst(isequal(j),active))
        end

        nn_chain!(active,nearest,merge!)
        return collect_groups(members_dict,records_dict,heights)
    end

    """
    NJ grouping on q (see compute_q_cost in pairwise_comparisons.jl) with r, mu and weight fixed at the iteration's values
    (the same in every partition, updated between iterations), which makes q reducible:
        q(u,k) = w_i*q(i,k) + w_j*q(j,k) + weight*w_i*w_j*|c_i - c_j|^2 >= min(q(i,k),q(j,k))
    Objects are kept sorted by |c - mu|, largest first, so nj_nearest can stop early. Each merge is a UNJ merge
    (a = spread - height, w = each child's share of cells; the new node takes slot i):
        branch_i        = pair distance/2 + (R_i - R_j)/(2*(r-2)), R_i - R_j = r*(|c_i - mu|^2 - |c_j - mu|^2) + (r-2)*(a_i - a_j)
        merged centroid = w_i*c_i + w_j*c_j
        merged a        = w_i*(a_i - branch_i) + w_j*(a_j - branch_j) + w_i*w_j*|c_i - c_j|^2 (exact: same as updating the NJ distances)
    r <= 2: the last two objects of the whole tree, whose q is undefined, simply merge (cost = their NJ distance, even branches)
    """
    function nj_grouping(X,groupsizes,spreads,heights,threshold,global_sums)
        n = length(X)
        r,centroid_sum = nj_sums(X,global_sums)
        M = stack(X) # column k = centroid held by slot k
        sizes = Float64.(groupsizes)
        heights = Float64.(heights)
        spread_minus_height = Float64.(spreads) .- heights # a
        members_dict = Dict(i => [i] for i in 1:n)
        records_dict = Dict(i => Tuple[] for i in 1:n)
        node_ids = collect(1:n)
        next_id = Ref(n)
        mu = centroid_sum ./ r
        weight = r > 2 ? 2/(r-2) : NaN
        X_centered,sq_norms,norms = center_inputs(X,r,centroid_sum)
        active = sortperm(norms,rev=true) # kept sorted by |c - mu|, largest first

        function nearest(i,previous)
            q = previous == 0 ? nextfloat(threshold) : compute_q_cost(X_centered,i,previous,sq_norms,weight)
            return nj_nearest(i,active,X_centered,sq_norms,norms,weight,q;partner=previous)
        end

        function merge!(i,j,q)
            a_i = spread_minus_height[i]
            a_j = spread_minus_height[j]
            pair_sq_distance = sum(abs2,view(M,:,i) .- view(M,:,j))
            pair_distance = max(pair_sq_distance + a_i + a_j,0.0) # negative values (rare, after heights are subtracted) become 0
            if r > 2
                row_sum_diff = r*(sq_norms[i]-sq_norms[j]) + (r-2)*(a_i-a_j)
                branch_i = clamp(pair_distance/2 + row_sum_diff/(2*(r-2)),0.0,pair_distance)
            else
                q = pair_sq_distance + a_i + a_j
                branch_i = pair_distance/2
            end
            branch_j = pair_distance - branch_i
            w_i = sizes[i]/(sizes[i]+sizes[j])
            w_j = sizes[j]/(sizes[i]+sizes[j])

            spread_minus_height[i] = w_i*(a_i-branch_i) + w_j*(a_j-branch_j) + w_i*w_j*pair_sq_distance
            heights[i] = w_i*(heights[i]+branch_i) + w_j*(heights[j]+branch_j)
            sizes[i] += sizes[j]
            M[:,i] .= w_i .* view(M,:,i) .+ w_j .* view(M,:,j)

            next_id[] += 1
            append!(records_dict[i],pop!(records_dict,j))
            push!(records_dict[i],(next_id[],node_ids[i],node_ids[j],q,branch_i,branch_j))
            append!(members_dict[i],pop!(members_dict,j))
            node_ids[i] = next_id[]

            # keep active sorted: the merged centroid has a new |c - mu|
            X_centered[:,i] .= view(M,:,i) .- mu
            sq_norms[i] = sum(abs2,view(X_centered,:,i))
            norms[i] = sqrt(sq_norms[i])
            filter!(k -> k != i && k != j,active)
            insert!(active,searchsortedfirst(active,i;by=k -> norms[k],rev=true),i)
        end

        if r <= 2
            if n == 2
                merge!(1,2,NaN)
            end
        else
            nn_chain!(active,nearest,merge!)
        end
        return collect_groups(members_dict,records_dict,heights)
    end

    """
    Groups of one set of objects
        C: cost matrix (ward, average; see cost_matrix in pairwise_comparisons.jl); nothing for nj, whose costs come from the
           centroids X and global_sums (nothing: X is the whole iteration)
    returns per group: member indices, merges (see collect_groups), height (nj; 0 otherwise)
    """
    function grouping_process(linkage,C,X,sizes,spreads,heights,threshold,global_sums)
        if linkage == "ward"
            return matrix_grouping(C,threshold,sizes,ward_update)
        elseif linkage == "average"
            return matrix_grouping(C,threshold,sizes,average_update)
        end
        return nj_grouping(X,sizes,spreads,heights,threshold,global_sums)
    end
end