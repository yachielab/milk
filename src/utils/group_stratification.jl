module GroupStratification

    using Glob
    using Distributed

    using ..FileHandling: load_milk_binaries,write_milk_binaries,write_group_results,open_file_write,metadata_path,rm_milk_files
    using ..PairwiseComparisons: euclidean_distance,cost_matrix,percentile_threshold
    using ..HPC: submit_stratification_batch_array_jobs,read_stratification_parameters
    using ..Linkage: grouping_process

    export stratification_process_direct_execution,
           stratification_process_distributed_execution,
           partitioned_group_stratification,
           batch_group_stratification_hpc_mode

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

    function stratification_process_direct_execution(;data_dict,groupsize_dict,spread_dict,height_dict,label,invariant_args)
        """
        This is only called when performing direct execution of recursive iterations.
        In such cases, there is only a single file to work with, so no need to distribute computing.
        """
        linkage = invariant_args["linkage"]
        output_dir = invariant_args["output-dir"]

        start_time = time()

        representative_dict,groups_dict,distances_dict,representative_spread_dict,representative_height_dict,merges_dict,threshold = group_objects(
            linkage,
            data_dict,
            groupsize_dict,
            spread_dict,
            height_dict,
            nothing,
            invariant_args["percentile"],
            nothing
        )
        total_groupsize_dict = Dict(id => sum(groupsize_dict[m] for m in group) for (id,group) in groups_dict)

        n = length(data_dict)
        G = length(representative_dict)
        N = sum(values(total_groupsize_dict))
        elapsed_time = round((time()-start_time)/60,digits=2)
        @info "\t[$label] $G groups; $n objects ($N total); threshold: $(round(threshold,digits=4)) (computed); runtime: $(elapsed_time) min"

        write_group_results(
            path=joinpath(output_dir,"$(label).groups.jsonl.gz"),
            label=label,
            stage="direct_stratification_process",
            n_input_objects=N,
            n_groups=G,
            groups=groups_dict,
            total_groupsize_dict=total_groupsize_dict,
            distances_dict=distances_dict,
            threshold=threshold,
            merges_dict=merges_dict
        )
        return representative_dict,total_groupsize_dict,representative_spread_dict,representative_height_dict
    end

    function stratification_process_distributed_execution(path,output_dir,invariant_args,iteration_args)
        threshold = iteration_args["threshold"]
        linkage = invariant_args["linkage"]
        label = replace(basename(path),r"\.ids$" => "")
        representatives_path = joinpath(output_dir,"$(label).representatives.ids")
        groups_path = joinpath(output_dir,"$(label).groups.jsonl.gz")

        start_time = time()

        data_dict,info_dict = load_milk_binaries(path)
        if isempty(data_dict)
            write_milk_binaries(Dict{String,Vector{Float32}}(),Dict{String,Int}(),representatives_path)
            open_file_write(groups_path) do file end
            touch(metadata_path(groups_path))
            touch(joinpath(output_dir,"$(label).flag"))
            return "\t[$label] 0 objects"
        end

        representative_dict,groups_dict,distances_dict,representative_spread_dict,representative_height_dict,merges_dict,threshold = group_objects(
            linkage,
            data_dict,
            info_dict.size,
            info_dict.spread,
            info_dict.height,
            threshold,
            invariant_args["percentile"],
            iteration_args["global_sums"]
        )
        total_groupsize_dict = Dict(id => sum(info_dict.size[m] for m in group) for (id,group) in groups_dict)

        n = length(data_dict)
        G = length(representative_dict)
        N = sum(values(total_groupsize_dict))
        elapsed_time = round((time()-start_time)/60,digits=2)
        info = "\t[$label] $G groups; $n objects ($N total); threshold: $(round(threshold,digits=4)) (predefined); $(nworkers()) CPU(s); runtime: $(elapsed_time) min"

        write_milk_binaries(representative_dict,total_groupsize_dict,representatives_path;spread_dict=representative_spread_dict,height_dict=representative_height_dict)
        write_group_results(
            path=groups_path,
            label=label,
            stage="batch_stratification_process",
            n_input_objects=N,
            n_groups=G,
            groups=groups_dict,
            total_groupsize_dict=total_groupsize_dict,
            distances_dict=distances_dict,
            threshold=threshold,
            merges_dict=merges_dict
        )
        rm_milk_files(path)
        touch(joinpath(output_dir,"$(label).flag"))
        return info
    end

    """
    Groups one set of objects with the run's linkage (threshold = nothing: percentile p of this set). Each object carries its
    centroid, size, spread (mean squared distance of its cells to the centroid) and height (nj: mean branch length down to its
    cells; 0 otherwise). Each new group gets the size-weighted centroid of its members, is named after the member closest to
    it, and carries its spread, height and merges (see collect_groups in linkage.jl)
    returns per group (keyed by representative id): centroid, member ids, member distances to the centroid, spread, height,
    merges; and the threshold
    """
    function group_objects(linkage,data_dict,groupsize_dict,spread_dict,height_dict,threshold,p,global_sums)
        ids = sort!(collect(keys(data_dict)))
        X = [Float64.(data_dict[id]) for id in ids]
        sizes = [groupsize_dict[id] for id in ids]
        spreads = [spread_dict[id] for id in ids]
        heights = [height_dict[id] for id in ids]

        C = linkage == "nj" ? nothing : cost_matrix(linkage,X,sizes,spreads)
        if isnothing(threshold)
            threshold = percentile_threshold(linkage,C,X,spreads,heights,p,global_sums)
        end
        groups,merges,group_heights = grouping_process(linkage,C,X,sizes,spreads,heights,threshold,global_sums)

        representative_dict = Dict{String,Vector{Float32}}()
        groups_dict = Dict{String,Vector{String}}()
        distances_dict = Dict{String,Vector{Float32}}()
        representative_spread_dict = Dict{String,Float64}()
        representative_height_dict = Dict{String,Float64}()
        merges_dict = Dict{String,Vector}()
        for (g,group) in enumerate(groups)
            weights = sizes[group]
            centroid = sum(weights[x]*data_dict[ids[m]] for (x,m) in enumerate(group)) / sum(weights)
            dists = [euclidean_distance(data_dict[ids[m]],centroid) for m in group]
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
end