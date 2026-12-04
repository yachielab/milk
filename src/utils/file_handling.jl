module FileHandling

    using JSON
    using Glob
    using Logging
    using CodecZlib
    using Statistics

    export load_groups_as_dictionary,
        write_group_results,
        batch_partitioned_files,
        open_file_write,
        open_file_read,
        clean_directory,
        final_cleanup,
        write_values_as_txt,
        metadata_path,
        binary_path,
        group_meta_path,
        stream_binary_file,
        load_milk_binaries,
        write_milk_binaries,
        convert_input_csv_to_binaries,
        prepare_milk_input,
        GroupCache,
        cache_meta_path,
        cache_binary_path,
        load_milk_cache,
        jsonl_path,
        count_rows,
        load_group_spreads,
        load_group_heights,
        mv_milk_files,
        open_file_limit,
        rm_milk_files,
        open_milk_files,
        close_milk_files,
        read_binary_rows,
        load_milk_binary_matrix,
        load_milk_group_information,
        get_threshold,
        get_iteration,
        tree_level_path,
        leaves_path,
        symlink_milk_files,
        write_tree_level

    ########## inline helpers ##########
    function metadata_path(groups_path)
        return replace(groups_path,r"\.jsonl\.gz$" => ".metadata.tsv")
    end

    function binary_path(ids_path)
        if !endswith(ids_path,".ids")
            error("Expected a .ids path: $(ids_path)")
        end
        return replace(ids_path,r"\.ids$" => ".bin")
    end

    # .group.tsv: one row per object, in the order of the .ids file; tab-separated
    #   id, size, spread, radius, stage, n_cached, height
    #   spread   mean squared distance of the leaves under the object to its centroid (NaN if not computed)
    #   radius   upper bound on the distance of the leaves under the object to its centroid (NaN if not computed)
    #   stage    stage at which the object was created (0 outside incremental runs)
    #   n_cached number of cached objects (0 without a cache)
    #   height   mean branch length from the object down to its leaves (neighbor joining; 0 otherwise)
    function group_meta_path(ids_path)
        if !endswith(ids_path,".ids")
            error("Expected a .ids path: $(ids_path)")
        end
        return replace(ids_path,r"\.ids$" => ".group.tsv")
    end

    function cache_meta_path(ids_path)
        return replace(ids_path,r"\.ids$" => ".cache.tsv")
    end

    function cache_binary_path(ids_path)
        return replace(ids_path,r"\.ids$" => ".cache.bin")
    end

    function jsonl_path(ids_path)
        return replace(ids_path,r"\.ids$" => ".groups.jsonl.gz")
    end
    ####################################

    function count_rows(ids_path)
        if !isfile(cache_meta_path(ids_path))
            return countlines(ids_path)
        end
        return countlines(cache_meta_path(ids_path))
    end

    function load_groups_as_dictionary(path)

        threshold = split(readline(metadata_path(path)),'\t')[4]

        groups = Dict{String,Vector{String}}()
        spread_dict = Dict{String,Any}()
        specificity_dict = Dict{String,Any}()
        resolution_dict = Dict{String,Any}()
        radius_dict = Dict{String,Float64}()
        distances_dict = Dict{String,Vector{Float64}}()
        open_file_read(path,gzip=true) do file
            for line in eachline(file)
                info = JSON.parse(line)
                representative_id = info["representative_id"]
                groups[representative_id] = info["group"]
                spread_dict[representative_id] = isempty(info["distances"]) ? nothing : mean(info["distances"]) 
                specificity_dict[representative_id] = isempty(info["specificity"]) ? nothing : mean(info["specificity"]) 
                resolution_dict[representative_id] = length(info["distances"])
                radius_dict[representative_id] = isempty(info["distances"]) ? 0.0 : maximum(info["distances"])
                distances_dict[representative_id] = Float64.(info["distances"])
            end
        end
        groups_dict = Dict(
            "groups" => groups,
            "threshold" => threshold,
            "spread" => spread_dict,
            "specificity" => specificity_dict,
            "resolution" => resolution_dict,
            "radius" => radius_dict,
            "distances" => distances_dict
        )
        return groups_dict
    end

    function write_group_metadata(;path,label,stage,n_cached,threshold,n_input_objects,n_groups,n_comparisons)
        open(metadata_path(path),"w") do file
            # columns: label, stage, n_cached, threshold, n_input_objects, n_groups, n_comparisons
            fields = [label,stage,n_cached,threshold,n_input_objects,n_groups,n_comparisons]
            println(file,join(fields,'\t'))
        end
    end

    function write_group_results(;path,label,stage,n_cached,n_input_objects,n_groups,groups,direct_groupsize_dict,
                                  total_groupsize_dict,distances_dict,specificity_dict,threshold,n_comparisons,cache_dict=nothing,merges_dict=nothing)

        write_group_metadata(
            path=path,
            label=label,
            stage=stage,
            n_cached=n_cached,
            threshold=threshold,
            n_input_objects=n_input_objects,
            n_groups=n_groups,
            n_comparisons=n_comparisons
        )

        open_file_write(path,gzip=true) do file
            for (representative_id,group) in groups
                group_info = Dict(
                    "label" => label,
                    "representative_id" => representative_id,
                    "group" => group,
                    "direct_group_size" => length(group),
                    "total_group_size" => total_groupsize_dict[representative_id],
                    "distances" => distances_dict[representative_id],
                    "specificity" => specificity_dict[representative_id]
                )
                if !isnothing(cache_dict)
                    cache = cache_dict[representative_id]
                    group_info["cache_ids"] = cache.cell_ids
                    group_info["cache_sizes"] = cache.subgroup_sizes
                    group_info["cache_radii"] = cache.subgroup_radii
                end
                if !isnothing(merges_dict)
                    group_info["merges"] = merges_dict[representative_id] # (child_a, child_b, cost, branch_a, branch_b) in order; children 1..m = members of "group", m+k = k-th merge
                end
                JSON.print(file,group_info)
                println(file)
            end
        end
        return
    end

    function stream_binary_file(f,ids_path)
        n = countlines(ids_path)
        if n == 0
            return
        end
        d = div(filesize(binary_path(ids_path)),4*n) # vector dimensionality (number of Float32 per row)
        vec = Vector{Float32}(undef,d)
        open(binary_path(ids_path)) do bin_io
            for id in eachline(ids_path)
                read!(bin_io,vec)
                f(id,vec)
            end
        end
    end

    function read_binary_rows(bin_path,rows,d)
        """ rows (sorted, 1-based) of a .bin file with d Float32 per row, one column per row """
        X = Matrix{Float32}(undef,d,length(rows))
        vec = Vector{Float32}(undef,d)
        open(bin_path) do binary_io
            for (j,row) in enumerate(rows)
                seek(binary_io,4*d*(row-1))
                X[:,j] = read!(binary_io,vec)
            end
        end
        return X
    end

    function load_milk_group_information(ids_path)
        info_dict = (
            size=Dict{String,Int}(),
            spread=Dict{String,Float64}(),
            radius=Dict{String,Float64}(),         
            stage=Dict{String,Int}(),
            n_cached=Dict{String,Int}(),
            height=Dict{String,Float64}()
        )
        for line in eachline(group_meta_path(ids_path))
            id,size,spread,radius,stage,n_cached,height = split(line,'\t')
            info_dict.size[id] = parse(Int,size)
            info_dict.spread[id] = parse(Float64,spread)
            info_dict.radius[id] = parse(Float64,radius)
            info_dict.stage[id] = parse(Int,stage)
            info_dict.n_cached[id] = parse(Int,n_cached)
            info_dict.height[id] = parse(Float64,height)
        end
        return info_dict
    end


    function load_milk_binary_matrix(ids_path)
        ids = readlines(ids_path)
        n = length(ids)
        m = div(filesize(binary_path(ids_path)),4*n)
        X = Matrix{Float32}(undef,m,n)
        open(binary_path(ids_path)) do io
            read!(io,X)
        end
        return ids,X
    end

    function load_milk_binaries(ids_path)
        """
        id => vector (Float32), and info_dict: every .group.tsv column as id => value
        (info_dict.size, .spread, .radius, .stage, .n_cached, .height; see group_meta_path for the columns)
        """
        data_dict = Dict{String,Vector{Float32}}()
        stream_binary_file(ids_path) do id,vec
            data_dict[id] = copy(vec)
        end
        info_dict = load_milk_group_information(ids_path)
        return data_dict,info_dict
    end

    function get_threshold(ids_path)
        line = readline(metadata_path(jsonl_path(ids_path)))
        return parse(Float64,split(line,"\t")[4])
    end

    function get_iteration(ids_path)
        return parse(Int,split(split(basename(ids_path),"iteration_")[end],'.')[1])
    end

    function load_group_spreads(ids_path)
        """ group id => spread (mean squared distance of the group's objects to its centroid) """
        spread_dict = Dict{String,Float64}()
        for line in eachline(group_meta_path(ids_path))
            fields = split(line,'\t')
            spread_dict[String(fields[1])] = parse(Float64,fields[3])
        end
        return spread_dict
    end


    function load_group_heights(ids_path)
        """ group id => height (mean branch length from the group down to its leaves; 0 for a single cell) """
        height_dict = Dict{String,Float64}()
        for line in eachline(group_meta_path(ids_path))
            fields = split(line,'\t')
            height_dict[String(fields[1])] = parse(Float64,fields[7])
        end
        return height_dict
    end

    function write_milk_binaries(data_dict,groupsize_dict,ids_path;
                                 spread_dict=nothing,height_dict=nothing,cache_dict=nothing)
        cache_flag = !isnothing(cache_dict)
        cache_meta_io = cache_flag ? open(cache_meta_path(ids_path),"w") : nothing
        cache_bin_io = cache_flag ? open(cache_binary_path(ids_path),"w") : nothing
        open(ids_path,"w") do id_io
            open(binary_path(ids_path),"w") do binary_io
                open(group_meta_path(ids_path),"w") do group_meta_io
                    for (id,vec) in data_dict
                        spread = isnothing(spread_dict) ? NaN : spread_dict[id] # spreads are computed by average linkage and neighbor joining
                        height = isnothing(height_dict) ? 0.0 : height_dict[id] # heights are computed only by neighbor joining
                        println(id_io,id)
                        write(binary_io,vec)
                        if cache_flag
                            cache = cache_dict[id]
                            fields = [id,groupsize_dict[id],spread,NaN,0,length(cache.cell_ids),height] # id, size, spread, radius, stage, n_cached, height
                            println(group_meta_io,join(fields,"\t"))
                            for k in eachindex(cache.cell_ids)
                                println(cache_meta_io,cache.cell_ids[k],'\t',cache.subgroup_sizes[k],'\t',cache.subgroup_radii[k])
                                write(cache_bin_io,cache.vecs[k])
                            end
                        else
                            fields = [id,groupsize_dict[id],spread,NaN,0,0,height] # id, size, spread, radius, stage, n_cached, height
                            println(group_meta_io,join(fields,"\t"))
                        end
                    end
                end
            end
        end
        if cache_flag
            close(cache_meta_io)
            close(cache_bin_io)
        end
    end

    function _read_group_cache(cache_meta_io,cache_bin_io,n_cached,d)
        """ reads the next n_cached cached objects (one group) from open cache files
        """
        cache = GroupCache(String[],Vector{Float32}[],Int[],Float64[])
        for _ in 1:n_cached
            cell_id,subgroup_size,subgroup_radius = split(readline(cache_meta_io),'\t')
            vec = Vector{Float32}(undef,d)
            read!(cache_bin_io,vec)
            push!(cache.cell_ids,String(cell_id))
            push!(cache.vecs,vec)
            push!(cache.subgroup_sizes,parse(Int,subgroup_size))
            push!(cache.subgroup_radii,parse(Float64,subgroup_radius))
        end
        return cache
    end

    function load_milk_cache(ids_path,data_dict,groupsize_dict;keep_ids=nothing)
        """ group id => GroupCache. Without cache files, each group in data_dict is cached as its own representative.
        With keep_ids, only those groups are loaded; the rest of the file is streamed past (memory bounded by keep_ids).
        """
        cache_dict = Dict{String,GroupCache}()
        if !isfile(cache_meta_path(ids_path))
            for (id,vec) in data_dict
                # representative caching
                cache_dict[id] = GroupCache([id],[vec],[groupsize_dict[id]],[0.0])
            end
            return cache_dict
        end
        d = isempty(data_dict) ? 0 : length(first(values(data_dict)))
        open(cache_meta_path(ids_path)) do cache_meta_io
            open(cache_binary_path(ids_path)) do cache_bin_io
                for line in eachline(group_meta_path(ids_path))
                    fields = split(line,'\t') # id, size, spread, radius, stage, n_cached, height
                    id = fields[1]
                    n_cached = parse(Int,fields[6])
                    if isnothing(keep_ids) || String(id) in keep_ids
                        cache_dict[String(id)] = _read_group_cache(cache_meta_io,cache_bin_io,n_cached,d)
                    else
                        for _ in 1:n_cached
                            readline(cache_meta_io)
                        end
                        skip(cache_bin_io,4*d*n_cached) # Float32
                    end
                end
            end
        end
        return cache_dict
    end

    function convert_input_csv_to_binaries(csv_path,ids_path)
        nan_count = 0
        open(ids_path,"w") do id_io
            open(binary_path(ids_path),"w") do binary_io
                open(group_meta_path(ids_path),"w") do group_meta_io
                    open_file_read(csv_path,gzip=endswith(csv_path,".gz")) do instream
                        for line in eachline(instream)
                            entry = split(line,",")
                            vec = [val == "" ? NaN32 : parse(Float32,val) for val in entry[2:end]]
                            if any(isnan,vec)
                                nan_count += 1
                                continue
                            end
                            println(id_io,entry[1])
                            write(binary_io,vec)
                            fields = [entry[1],1,0.0,0.0,0,0,0.0] # id, size, spread, radius, stage, n_cached, height
                            println(group_meta_io,join(fields,"\t"))
                        end
                    end
                end
            end
        end
        if nan_count > 0
            @warn "Dropped $(nan_count) rows with missing values from $(csv_path)"
        end
    end

    struct GroupCache
        cell_ids::Vector{String}
        vecs::Vector{Vector{Float32}}
        subgroup_sizes::Vector{Int}
        subgroup_radii::Vector{Float64}
    end

    function mv_milk_files(src_ids_path,dst_ids_path;force=false)
        """ moves .ids/.bin/.group.tsv, plus .cache.tsv/.cache.bin if present """
        mv(src_ids_path,dst_ids_path;force=force)
        mv(binary_path(src_ids_path),binary_path(dst_ids_path);force=force)
        mv(group_meta_path(src_ids_path),group_meta_path(dst_ids_path);force=force)
        if isfile(cache_meta_path(src_ids_path))
            mv(cache_meta_path(src_ids_path),cache_meta_path(dst_ids_path);force=force)
            mv(cache_binary_path(src_ids_path),cache_binary_path(dst_ids_path);force=force)
        end
    end

    function batch_partitioned_files(partition_dir,label,invariant_args)

        function get_batch_directory(b)
            batch_label = "batch_$(lpad(string(b),8,'0'))"
            return joinpath(partition_dir,"$(label).$(batch_label).work")
        end

        pattern = "*.ids"
        paths = sort(glob(pattern,partition_dir))

        files = []
        batches = []
        if length(paths) > invariant_args["batch-size"]
            for (b,batch) in enumerate(Iterators.partition(paths,invariant_args["batch-size"]))
                batch_dir = get_batch_directory(b)
                mkpath(batch_dir)
                push!(batches,batch_dir)
                for path in batch
                    updated_path = joinpath(batch_dir,basename(path))
                    push!(files,updated_path)
                    mv_milk_files(path,updated_path)
                end
            end
        else
            batch_dir = get_batch_directory(0)
            mkpath(batch_dir)
            push!(batches,batch_dir)
            for path in paths
                updated_path = joinpath(batch_dir,basename(path))
                push!(files,updated_path)
                mv_milk_files(path,updated_path)
            end
        end
        return files,batches
    end

    function open_file_write(f::Function, path::AbstractString; gzip::Bool=true)
        stream = gzip ? GzipCompressorStream(open(path,"w")) : open(path,"w")
        try
            return f(stream)  # Pass the stream to the function
        finally
            close(stream)  # Ensure the stream is closed properly
        end
    end

    function open_file_read(f::Function, path::AbstractString; gzip::Bool=true)
        stream = gzip ? GzipDecompressorStream(open(path,"r")) : open(path, "r")
        try
            return f(stream)  # Pass the stream to the function
        finally
            close(stream)  # Ensure the stream is closed properly
        end
    end

    function open_file_limit()
        limit = try readchomp(`sh -c "ulimit -n"`) catch; "1024" end
        if limit == "unlimited"
            return 65536
        end
        return parse(Int,limit)
    end

    function rm_milk_files(ids_path)
        rm(ids_path)
        rm(binary_path(ids_path))
        rm(group_meta_path(ids_path))
        rm(cache_meta_path(ids_path),force=true)
        rm(cache_binary_path(ids_path),force=true)
    end

    function clean_directory(work_dir,partition_dir,exclusion_set;keep_representatives=false)
        rm(partition_dir,recursive=true)
        if !keep_representatives
            for path in glob("*.representatives.ids",work_dir)
                if path in exclusion_set continue end
                rm_milk_files(path)
            end
        end
        for path in glob("*.input.ids",work_dir)
            if islink(path) && !isfile(path) # broken symlink: its representatives were deleted above
                rm_milk_files(path)
            end
        end
        return
    end

    function open_milk_files(ids_path,mode;cache=false)
        """ .ids/.bin/.group.tsv (and .cache.tsv/.cache.bin with cache=true) opened together """
        return (
            ids = open(ids_path,mode),
            bin = open(binary_path(ids_path),mode),
            group = open(group_meta_path(ids_path),mode),
            cache_meta = cache ? open(cache_meta_path(ids_path),mode) : nothing,
            cache_bin = cache ? open(cache_binary_path(ids_path),mode) : nothing
        )
    end

    function close_milk_files(files)
        for io in files
            if !isnothing(io)
                close(io)
            end
        end
    end

    function final_cleanup(output_dir;keep_representatives=false)
        pathlist = [
            glob("*.ids",output_dir);
            glob("*.bin",output_dir);
            glob("*.group.tsv",output_dir);
            glob("*.cache.tsv",output_dir)
        ]
        for path in pathlist
            if keep_representatives && !islink(path) # kept: representatives (regular files); input links still removed
                continue
            end
            rm(path)
        end
        return
    end

    function write_values_as_txt(values,path)
        open(path,"w") do handle
            for value in values
                write(handle,"$value\n")
            end
        end
    end

    function prepare_milk_input(csv_path,label)
        milk_input_dir = joinpath(dirname(csv_path),"$(label).input")
        file_label = replace(basename(csv_path),r"\.csv(\.gz)?$" => "")

        ids_path = joinpath(milk_input_dir,"$(file_label).ids")
        source_path = joinpath(milk_input_dir,"$(file_label).source")
        source = "$(filesize(csv_path)),$(mtime(csv_path))"

        if isfile(source_path) && read(source_path,String) == source && isfile(group_meta_path(ids_path)) &&
           length(split(readline(group_meta_path(ids_path)),'\t')) == 7
            @info "Using existing MILK binaries: $(ids_path)"
            return ids_path
        end

        @info "Converting input file to MILK binaries: $(ids_path)"
        @info "\tInput: $(csv_path)"
        @info "\tBinaries: $(milk_input_dir)"
        mkpath(milk_input_dir)
        tmp_ids_path = joinpath(milk_input_dir,"$(file_label).tmp_$(getpid()).ids")
        convert_input_csv_to_binaries(csv_path,tmp_ids_path)
        mv_milk_files(tmp_ids_path,ids_path;force=true)
        write(source_path,source)
        return ids_path
    end

    function tree_level_path(output_dir,label,iteration)
        return joinpath(output_dir,"$(label).iteration_$(lpad(iteration,8,'0')).ids")
    end

    function leaves_path(output_dir,label,tag)
        return joinpath(output_dir,"$(label).leaves.$(tag).ids")
    end

    function symlink_milk_files(src_ids_path,dst_ids_path)
        """ symlinks .ids/.bin/.group.tsv to the resolved source (links never chain) """
        symlink(realpath(src_ids_path),dst_ids_path)
        symlink(realpath(binary_path(src_ids_path)),binary_path(dst_ids_path))
        symlink(realpath(group_meta_path(src_ids_path)),group_meta_path(dst_ids_path))
    end

    function write_tree_level(previous_ids_paths,groups,threshold,ids_path,stage;node_stage_dict=Dict{String,Int}())
        """
        One tree level, computed from its members (the level below; at iteration 0 the objects, possibly from several input
        binaries) and its groups (node id => member ids): each node's centroid, size, spread (mean squared distance of its
        objects to the centroid) and radius (upper bound), plus its groups file (member distances to the centroid; threshold
        in the metadata). Stage: node_stage_dict for existing nodes, else stage.
        """
        previous_dict = Dict{String,Vector{Float32}}()
        previous_size_dict = Dict{String,Int}()
        previous_spread_dict = Dict{String,Float64}()
        previous_radius_dict = Dict{String,Float64}()
        for previous_ids_path in previous_ids_paths
            data_dict,info_dict = load_milk_binaries(previous_ids_path)
            merge!(previous_dict,data_dict)
            merge!(previous_size_dict,info_dict.size)
            merge!(previous_spread_dict,info_dict.spread)
            merge!(previous_radius_dict,info_dict.radius)
        end

        total_size_dict = Dict{String,Int}()
        distances_dict = Dict{String,Vector{Float32}}()
        specificity_dict = Dict{String,Vector{Int32}}()
        files = open_milk_files(ids_path,"w")
        for (id,members) in groups
            X_members = stack(Float64.(previous_dict[member]) for member in members) # m x members
            member_sizes = [previous_size_dict[member] for member in members]
            size = sum(member_sizes)
            centroid = X_members*member_sizes/size
            d = [sqrt(sum(abs2,X_members[:,k] .- centroid)) for k in eachindex(members)] # member centroid to node centroid
            spread = sum(member_sizes .* ([previous_spread_dict[member] for member in members] .+ d.^2))/size
            radius = maximum(d .+ [previous_radius_dict[member] for member in members])

            println(files.ids,id)
            write(files.bin,Float32.(centroid))
            # id, size, spread, radius, stage, n_cached, height; existing nodes keep their stage
            println(files.group,join([id,size,spread,radius,get(node_stage_dict,id,stage),0,0.0],'\t'))

            total_size_dict[id] = size
            distances_dict[id] = Float32.(d)
            specificity_dict[id] = Int32[] # not recomputed (stratification only)
        end
        close_milk_files(files)

        write_group_results(
            path=jsonl_path(ids_path),
            label=replace(basename(ids_path),r"(\.tmp)?\.ids$" => ""),
            stage="tree_level",
            n_cached=0,
            n_input_objects=sum(values(total_size_dict)),
            n_groups=length(groups),
            groups=groups,
            direct_groupsize_dict=nothing, # unused by write_group_results (computed from the group)
            total_groupsize_dict=total_size_dict,
            distances_dict=distances_dict,
            specificity_dict=specificity_dict,
            threshold=threshold,
            n_comparisons=0
        )
    end
end