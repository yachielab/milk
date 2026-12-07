module GroupStratification

    using Glob
    using Distributed

    using ..FileHandling: load_milk_binaries,write_milk_binaries,write_group_results,open_file_write,metadata_path,
                          rm_milk_files,GroupCache,count_rows,load_milk_cache
    using ..PairwiseComparisons: map_distance_function,compute_pairwise_distance_matrix,compute_euclidean_distance,size_weighted_distance_matrix
    using ..HPC: submit_stratification_batch_array_jobs,read_stratification_parameters
    using ..Linkage: upper_triangle_percentile,threshold_bound_kmedoids,centroid_linkage_costs,centroid_linkage_groups

    export stratification_process_direct_execution,
           stratification_process_distributed_execution,
           partitioned_group_stratification,
           batch_group_stratification_hpc_mode,
           centroid_stratification,
           medoid_stratification,
           update_cache

    function partitioned_group_stratification(;batches,files,label,partition_dir,invariant_args,iteration_args)
        b = length(batches)
        if (b == 1 || !invariant_args["hpc-mode"])
            pathlist = sort(files)
            start_time = time()
            info_list = pmap(path -> stratification_process_distributed_execution(path,partition_dir,invariant_args,iteration_args), pathlist)
            GC.gc()
            elapsed_time = round((time()-start_time)/60,digits=2)
            if invariant_args["verbose"]
                @info "\tPartitioned group stratification complete! $elapsed_time min to proceses $(length(files)) files"
                for info in info_list
                    @info info
                end
            end
        else
            @info "\tSubmitting $b batches as an array job..."
            submit_stratification_batch_array_jobs(
                batches=batches,
                files=files,
                label=label,
                partition_dir=partition_dir,
                invariant_args=invariant_args,
                iteration_args=iteration_args
            )
        end
        return
    end

    function batch_group_stratification_hpc_mode(;input_dir,parameters_path)
        parameters = read_stratification_parameters(parameters_path)
        invariant_args = parameters["invariant_args"]
        iteration_args = parameters["iteration_args"]
        output_dir = parameters["output-dir"]

        @info "Starting distributed stratification process"
        @info "  $(nworkers()) workers"
        @info "  Input batch directory: $(input_dir)"
        @info "  Parameters: $(parameters_path)"
        @info "  Threshold: $(iteration_args["threshold"])"
        @info "  Percentile: $(invariant_args["percentile"])"
        @info "  Metric: $(invariant_args["metric"])"
        @info "  Linkage: $(invariant_args["linkage"])"
        @info "  Cache size: $(invariant_args["cache-size"])"
        @info "  Size-weighted: $(invariant_args["size-weighted"])"
        @info "  Output directory: $(output_dir)"
        flush(stdout)

        @info "Initiating the pmap distributed call"
        flush(stdout)
        pathlist = sort(glob("*.ids",input_dir))
        info_list = pmap(path -> stratification_process_distributed_execution(path,output_dir,invariant_args,iteration_args), pathlist)
        if invariant_args["verbose"]
            for info in info_list
                @info info
            end
        end
    end

    function stratification_process_direct_execution(;data_dict,groupsize_dict,spread_dict,height_dict,cache_dict,label,invariant_args)
        """
        This is only called when performing direct execution of recursive iterations.
        In such cases, there is only a single file to work with, so no need to distribute computing.
        """
        perc = invariant_args["percentile"]
        linkage = invariant_args["linkage"]
        cache_size = invariant_args["cache-size"]
        size_weighted = invariant_args["size-weighted"]
        output_dir = invariant_args["output-dir"]
        distance_function = map_distance_function(invariant_args["metric"])

        start_time = time()

        D,ids,n_comparisons = linkage == "nj" ? (nothing,sort!(collect(keys(data_dict))),0) : compute_pairwise_distance_matrix(data_dict,distance_function;cache_dict=(cache_size >= 1 ? cache_dict : nothing)) # nj: centroids only
        optimized_dict,optimized_groups,distances_dict,specificity_dict,optimized_spread_dict,optimized_height_dict,merges_dict,threshold = group_objects(
            linkage,data_dict,groupsize_dict,spread_dict,height_dict,D,ids,nothing,perc,nothing,size_weighted)
        direct_groupsize_dict = Dict( id => length(group) for (id,group) in optimized_groups )
        total_groupsize_dict = Dict(id => sum(groupsize_dict[m] for m in group) for (id,group) in optimized_groups)


        end_time = time()
        n = length(data_dict)
        G = length(optimized_dict)
        t = round(threshold,digits=4)
        N = sum(values(total_groupsize_dict))
        elapsed_time = round((end_time-start_time)/60,digits=2)

        @info "\t[$label] $G groups; $n objects ($N total); threshold: $t (computed); $n_comparisons comparisons (1 CPU(s)); runtime: $(elapsed_time) min"
        
        cache_dict = cache_size >= 1 ? update_cache(optimized_dict,optimized_groups,cache_dict,cache_size,distance_function) : nothing
        groups_path = joinpath(output_dir,"$(label).groups.jsonl.gz")
        write_group_results(
            path=groups_path,
            label=label,
            stage="direct_stratification_process",
            n_cached=isnothing(cache_dict) ? G : sum(length(cache.cell_ids) for cache in values(cache_dict)),
            n_input_objects=N,
            n_groups=G,
            groups=optimized_groups,
            direct_groupsize_dict=direct_groupsize_dict,
            total_groupsize_dict=total_groupsize_dict,
            distances_dict=distances_dict,
            specificity_dict=specificity_dict,
            threshold=threshold,
            n_comparisons=n_comparisons,
            cache_dict=cache_dict,
            merges_dict=merges_dict
        )
        return optimized_dict,total_groupsize_dict,cache_dict,optimized_spread_dict,optimized_height_dict
    end

    """
    Cache of one new group: its representative plus up to `cache_size` extra cells, picked
    farthest-first from the cached cells of the groups it merged. Each cached cell stands for the
    pooled cells nearest to it (subgroup_size = their summed sizes, subgroup_radius = the largest
    distance to them plus their own radius).
    """
    function _update_cache_group(representative_id,representative_vec,member_caches,cache_size,distance_function)
        pooled_ids = reduce(vcat,(cache.cell_ids for cache in member_caches))
        pooled_vecs = reduce(vcat,(cache.vecs for cache in member_caches))
        pooled_sizes = reduce(vcat,(cache.subgroup_sizes for cache in member_caches))
        pooled_radii = reduce(vcat,(cache.subgroup_radii for cache in member_caches))
        n = length(pooled_ids)

        cache_ids = [representative_id]
        cache_vecs = [representative_vec]

        # each pooled cell -> its nearest cached cell
        nearest_dist = [distance_function(vec,representative_vec) for vec in pooled_vecs]
        nearest_cached = ones(Int,n) # initially, they are all closest to representative
        nearest_dist[pooled_ids .== representative_id] .= 0 # representative's own row is already cached

        # pos=1 is representative; plus one since "in addition to" representative
        for k in 2:cache_size+1
            j = argmax(nearest_dist) # farthest pooled cell from the cache
            nearest_dist[j] == 0 && break # everything already cached
            push!(cache_ids,pooled_ids[j])
            push!(cache_vecs,pooled_vecs[j])
            for (i,vec) in enumerate(pooled_vecs)
                updated_dist = distance_function(vec,pooled_vecs[j])
                if updated_dist < nearest_dist[i]
                    nearest_dist[i] = updated_dist
                    nearest_cached[i] = k
                end
            end
            nearest_dist[j] = 0 # exact: a cell's computed distance to itself can be ~1e-7 (cosine rounding)
            nearest_cached[j] = k
        end

        subgroup_sizes = zeros(Int,length(cache_ids))
        subgroup_radii = zeros(Float64,length(cache_ids))
        for i in 1:n
            subgroup_sizes[nearest_cached[i]] += pooled_sizes[i]
            subgroup_radii[nearest_cached[i]] = max(subgroup_radii[nearest_cached[i]],nearest_dist[i]+pooled_radii[i])
        end

        return GroupCache(cache_ids,cache_vecs,subgroup_sizes,subgroup_radii)
    end

    function update_cache(representative_dict,groups_dict,cache_dict,cache_size,distance_function)
        # note that members sorted so pooling order (and tie-breaking) doesn't depend on Dict order
        updated_cache_dict = Dict{String,GroupCache}()
        for (id,vec) in representative_dict
            member_caches = [cache_dict[m] for m in sort(groups_dict[id])]
            updated_cache_dict[id] =  _update_cache_group(id,vec,member_caches,cache_size,distance_function)
        end
        return updated_cache_dict
    end

    function stratification_process_distributed_execution(path,output_dir,invariant_args,iteration_args)
        threshold = iteration_args["threshold"]
        global_sums = iteration_args["global_sums"]
        perc = invariant_args["percentile"]
        linkage = invariant_args["linkage"]
        cache_size = invariant_args["cache-size"]
        size_weighted = invariant_args["size-weighted"]
        distance_function = map_distance_function(invariant_args["metric"])

        label = replace(basename(path),r"\.ids$" => "")

        start_time = time()

        n_comparisons = 0
        data_dict,info_dict = load_milk_binaries(path)
        groupsize_dict = info_dict.size
        spread_dict = info_dict.spread
        height_dict = info_dict.height
        cache_dict = cache_size >= 1 ? load_milk_cache(path,data_dict,groupsize_dict) : nothing
        if length(data_dict) < 2
            representatives_path = joinpath(output_dir,"$(label).representatives.ids")
            groups_path = joinpath(output_dir,"$(label).groups.jsonl.gz")
            if length(data_dict) == 0
                write_milk_binaries(Dict{String,Vector{Float32}}(),Dict{String,Int}(),representatives_path;cache_dict=cache_dict)
                open_file_write(groups_path) do file end
                touch(metadata_path(groups_path))
            else
                representative_id = collect(keys(data_dict))[1]
                write_milk_binaries(data_dict,groupsize_dict,representatives_path;spread_dict=spread_dict,height_dict=height_dict,cache_dict=cache_dict)
                write_group_results(
                    path=groups_path,
                    label=label,
                    stage="batch_stratification_process",
                    n_cached=count_rows(representatives_path),
                    n_input_objects=length(data_dict),
                    n_groups=1,
                    groups=Dict(representative_id => [representative_id]),
                    direct_groupsize_dict=Dict(representative_id => 1),
                    total_groupsize_dict=Dict(representative_id => groupsize_dict[representative_id]),
                    distances_dict=Dict(representative_id => Float32[]),
                    specificity_dict=Dict(representative_id => Int32[]),
                    threshold=threshold,
                    n_comparisons=n_comparisons,
                    cache_dict=cache_dict
                )
                rm_milk_files(path)
            end
            info = "\t[$label] 1 group; $(length(data_dict) ) objects ($(length(data_dict) ) total); threshold: $threshold (predefined); 0 comparisons ($(nworkers()) CPU(s)); runtime: 0 seconds"
            touch(joinpath(output_dir,"$(label).flag"))
            return info
        else
            D,ids,x = linkage == "nj" ? (nothing,sort!(collect(keys(data_dict))),0) : compute_pairwise_distance_matrix(data_dict,distance_function;cache_dict=cache_dict) # nj: centroids only
            n_comparisons += x
            optimized_dict,optimized_groups,distances_dict,specificity_dict,optimized_spread_dict,optimized_height_dict,merges_dict,threshold = group_objects(
                linkage,data_dict,groupsize_dict,spread_dict,height_dict,D,ids,threshold,perc,global_sums,size_weighted)
            direct_groupsize_dict = Dict( id => length(group) for (id,group) in optimized_groups )
            total_groupsize_dict = Dict( id => sum(groupsize_dict[m] for m in group) for (id,group) in optimized_groups )
            end_time = time()

            n = length(data_dict)
            G = length(optimized_dict)
            t = round(threshold,digits=4)
            N = sum(values(total_groupsize_dict))
            elapsed_time = round((end_time-start_time)/60,digits=2)

            info = "\t[$label] $G groups; $n objects ($N total); threshold: $t (predefined); $n_comparisons comparisons ($(nworkers()) CPU(s)); runtime: $(elapsed_time) min"

            representatives_path = joinpath(output_dir,"$(label).representatives.ids")
            groups_path = joinpath(output_dir,"$(label).groups.jsonl.gz")
            cache_dict = cache_size >= 1 ? update_cache(optimized_dict,optimized_groups,cache_dict,cache_size,distance_function) : nothing
            write_milk_binaries(optimized_dict,total_groupsize_dict,representatives_path;spread_dict=optimized_spread_dict,height_dict=optimized_height_dict,cache_dict=cache_dict)
            write_group_results(
                path=groups_path,
                label=label,
                stage="batch_stratification_process",
                n_cached=count_rows(representatives_path),
                n_input_objects=N,
                n_groups=G,
                groups=optimized_groups,
                direct_groupsize_dict=direct_groupsize_dict,
                total_groupsize_dict=total_groupsize_dict,
                distances_dict=distances_dict,
                specificity_dict=specificity_dict,
                threshold=threshold,
                n_comparisons=n_comparisons,
                cache_dict=cache_dict,
                merges_dict=merges_dict
            )
            rm_milk_files(path)
            touch(joinpath(output_dir,"$(label).flag"))
            return info
        end
    end

    """
    Groups one set of objects with the run's linkage (threshold = nothing: percentile p of this set)
    returns representatives (centroid or medoid vectors), groups (member ids), member distances to the representative,
    specificity (medoid; empty otherwise), spread, height and merges (centroid linkages; nothing for medoid), threshold
    """
    function group_objects(linkage,data_dict,groupsize_dict,spread_dict,height_dict,D,ids,threshold,p,global_sums,size_weighted)
        if linkage == "medoid"
            representative_dict,groups_dict,distances_dict,specificity_dict,threshold = medoid_stratification(data_dict,groupsize_dict,D,ids,threshold,p;size_weighted=size_weighted)
            return representative_dict,groups_dict,distances_dict,specificity_dict,nothing,nothing,nothing,threshold
        end
        representative_dict,groups_dict,distances_dict,representative_spread_dict,representative_height_dict,merges_dict,threshold = centroid_stratification(linkage,data_dict,groupsize_dict,spread_dict,height_dict,D,ids,threshold,p,global_sums)
        specificity_dict = Dict(id => Int32[] for id in keys(groups_dict))
        return representative_dict,groups_dict,distances_dict,specificity_dict,representative_spread_dict,representative_height_dict,merges_dict,threshold
    end

    """
    Centroid linkages (ward, average, nj; see centroid_linkage_costs in linkage.jl). Each object carries its centroid, size,
    spread (mean squared distance of its cells to the centroid) and height (nj: mean branch length down to its cells; 0 otherwise).
    Each new group gets the size-weighted centroid of its members, is named after the member closest to it, and carries its
    spread, height and merges (see local_merges in linkage.jl)
    """
    function centroid_stratification(linkage,data_dict,groupsize_dict,spread_dict,height_dict,D,ids,threshold,p,global_sums)
        X = [Float64.(data_dict[id]) for id in ids]
        sizes = [groupsize_dict[id] for id in ids]
        spreads = [spread_dict[id] for id in ids]
        heights = [height_dict[id] for id in ids]
        C,r,centroid_sum,threshold = centroid_linkage_costs(linkage,D,X,sizes,spreads,heights,threshold,p,global_sums)
        groups,merges,group_heights = centroid_linkage_groups(linkage,C,X,r,centroid_sum,threshold,sizes,spreads,heights)

        representative_dict = Dict{String,Vector{Float32}}()
        groups_dict = Dict{String,Vector{String}}()
        distances_dict = Dict{String,Vector{Float32}}()
        representative_spread_dict = Dict{String,Float64}()
        representative_height_dict = Dict{String,Float64}()
        merges_dict = Dict{String,Vector}()
        for (g,group) in enumerate(groups)
            weights = sizes[group]
            centroid = sum(weights[x]*data_dict[ids[m]] for (x,m) in enumerate(group)) / sum(weights)
            dists = [compute_euclidean_distance(data_dict[ids[m]],centroid) for m in group]
            representative_id = ids[group[argmin(dists)]] # named after the member closest to the centroid
            # merged spread: each member's own spread plus its squared offset to the new centroid, size-weighted
            spread = sum(weights[x]*(spreads[m]+dists[x]^2) for (x,m) in enumerate(group)) / sum(weights)

            representative_dict[representative_id] = centroid
            groups_dict[representative_id] = ids[group]
            distances_dict[representative_id] = dists
            representative_spread_dict[representative_id] = spread
            representative_height_dict[representative_id] = group_heights[g]
            merges_dict[representative_id] = merges[g]
        end
        return representative_dict,groups_dict,distances_dict,representative_spread_dict,representative_height_dict,merges_dict,threshold
    end

    function medoid_stratification(data_dict,groupsize_dict,D,ids,threshold,p;size_weighted=false)
        sizes = Float64[groupsize_dict[id] for id in ids]
        C = size_weighted ? size_weighted_distance_matrix(D,sizes) : D
        if isnothing(threshold)
            threshold = upper_triangle_percentile(C,p)
        end
        medoid_dict = threshold_bound_kmedoids(C,sizes,threshold)
        medoids = collect(keys(medoid_dict))

        representative_dict = Dict{String,Vector{Float32}}()
        groups_dict = Dict{String,Vector{String}}()
        distances_dict = Dict{String,Vector{Float32}}()
        specificity_dict = Dict{String,Vector{Int32}}()
        for (medoid,members) in medoid_dict
            medoid_id = ids[medoid]
            representative_dict[medoid_id] = data_dict[medoid_id]
            groups_dict[medoid_id] = ids[members]
            distances_dict[medoid_id] = Float32[D[i,medoid] for i in members if i != medoid] # unweighted: real distances
            specificity_dict[medoid_id] = Int32[count(C[i,m] <= threshold for m in medoids) for i in members if i != medoid]
        end
        return representative_dict,groups_dict,distances_dict,specificity_dict,threshold
    end
end
