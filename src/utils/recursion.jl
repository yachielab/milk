module Recursion

    using Logging

    using ..PairwiseComparisons: determine_percentile_threshold,map_distance_function,compute_pairwise_distance_matrix
    using ..GroupAggregation: group_aggregation
    using ..GroupStratification: partitioned_group_stratification,stratification_process_direct_execution
    using ..FileHandling: batch_partitioned_files,clean_directory,load_milk_binaries,
                          write_group_results,load_milk_cache,load_group_spreads,load_group_heights,
                          binary_path,group_meta_path
    using ..Partitioning: partition_input_file

    export recursive_processing_framework,
           recursive_processing_direct_execution

    """
    Sums over every object of one iteration (neighbor joining), streamed from its binaries:
        r                   = number of objects
        centroid_sum        = sum of object centroids
        sq_norm_sum         = sum of squared centroid norms
        residual_spread_sum = sum of (spread - height)
    """
    function compute_global_sums(ids_path)
        r = countlines(ids_path)
        d = div(filesize(binary_path(ids_path)),4*r) # number of Float32 per row
        centroid_sum = zeros(Float64,d)
        sq_norm_sum = 0.0
        vec = Vector{Float32}(undef,d)
        bin_io = open(binary_path(ids_path))
        for _ in 1:r
            read!(bin_io,vec)
            centroid_sum .+= vec
            sq_norm_sum += sum(abs2,vec)
        end
        close(bin_io)

        residual_spread_sum = 0.0
        for line in eachline(group_meta_path(ids_path))
            fields = split(line,'\t') # id, size, spread, radius, stage, n_cached, height
            residual_spread_sum += parse(Float64,fields[3]) - parse(Float64,fields[7])
        end

        global_sums = Dict(
            "r" => r,
            "centroid_sum" => centroid_sum,
            "sq_norm_sum" => sq_norm_sum,
            "residual_spread_sum" => residual_spread_sum
        )
        return global_sums
    end

    function recursive_processing_framework(;input_path,label,invariant_args)

        partition_dir,threshold_pathlist,floor_pathlist = partition_input_file(input_path,label,invariant_args)
        files,batches = batch_partitioned_files(partition_dir,label,invariant_args)
        @info "\tInput file partitioned into $(length(files)) files ($(length(batches)) batches)"
        flush(stdout)

        global_sums = nothing
        if invariant_args["linkage"] == "nj"
            global_sums = compute_global_sums(input_path) # NJ: sums over every object of this iteration
        end

        @info "\tDetermining threshold from $(length(threshold_pathlist)) random samples..."
        flush(stdout)
        if length(files) > 1
            start_time = time()
            threshold = determine_percentile_threshold(threshold_pathlist,invariant_args;global_sums=global_sums)
            floor_args = merge(invariant_args,Dict("percentile"=>0.0)) # percentile 0 = each sampled partition's closest pair
            floor = determine_percentile_threshold(floor_pathlist,floor_args;global_sums=global_sums)
            if floor > threshold
                @info "\tThreshold raised to progress floor: $(floor) (closest pair among $(length(floor_pathlist)) partitions)"
                threshold = floor
            end
            elapsed_time = round((time()-start_time)/60,digits=2)
            @info "\tGlobally-determined percentile threshold: $(threshold) ($(length(threshold_pathlist)) files; $elapsed_time min)"
            flush(stdout)
        else
            threshold = nothing
        end

        partitioned_group_stratification(
            batches=batches,
            files=files,
            threshold=threshold,
            label=label,
            partition_dir=partition_dir,
            invariant_args=invariant_args,
            global_sums=global_sums
        )

        representatives_path,groups_path = group_aggregation(
            label=label,
            threshold=threshold,
            input_path=input_path,
            partition_dir=partition_dir,
            invariant_args=invariant_args
        )
        exclusion_set = Set{String}([representatives_path])
        clean_directory(invariant_args["output-dir"],partition_dir,exclusion_set;keep_representatives=invariant_args["keep-intermediate-files"])
        return representatives_path,groups_path
    end


    function recursive_processing_direct_execution(;representatives_path,iteration,label,invariant_args)
        """
        When population size is tractable (i.e., below partition threshold),
        carry out remaining recrusive iterations directly in a single function
        rather than the complete MILK framework, since the overhead becomes high
        for the latter.
        """
        @info "========== Starting encapsulated recursions..."

        distance_function = map_distance_function(invariant_args["metric"])

        data_dict,info_dict = load_milk_binaries(representatives_path)
        groupsize_dict = info_dict.size
        n = length(data_dict)

        cache_dict = invariant_args["cache-size"] >= 1 ? load_milk_cache(representatives_path,data_dict,groupsize_dict) : nothing
        spread_dict = load_group_spreads(representatives_path)
        height_dict = load_group_heights(representatives_path)
        i = iteration
        full_label = "$(label).iteration_$(lpad(string(i),8,'0'))"
        while n > invariant_args["sample-size"]
            @info "Iteration: $i ($n objects)"
            flush(stdout)
            n_previous = n
            data_dict,groupsize_dict,cache_dict,spread_dict,height_dict = stratification_process_direct_execution(
                data_dict=data_dict,
                groupsize_dict=groupsize_dict,
                spread_dict=spread_dict,
                height_dict=height_dict,
                perc=invariant_args["percentile"],
                cache_dict=cache_dict,
                cache_size=invariant_args["cache-size"],
                size_weighted=invariant_args["size-weighted"],
                distance_function=distance_function,
                linkage=invariant_args["linkage"],
                label=full_label,
                output_dir=invariant_args["output-dir"]
            )
            n = length(data_dict)

            if n == n_previous
                error("No groups merged at iteration $i ($n objects)! Stopping to avoid an infinity loop.")
            end

            @info "\t$n objects after recursive iteration."
            i += 1
            full_label = "$(label).iteration_$(lpad(string(i),8,'0'))"
        end
        return
    end

end

