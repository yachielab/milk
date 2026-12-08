module FileHandling

    using JSON
    using Glob
    using Logging
    using CodecZlib

    export load_groups,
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
        normalize_row,
        prepare_milk_input,
        jsonl_path,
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
    #   id, size, spread, stage, height
    #   spread   mean squared distance of the leaves under the object to its centroid
    #   stage    stage at which the object was created (0 outside incremental runs)
    #   height   mean branch length from the object down to its leaves (neighbor joining; 0 otherwise)
    function group_meta_path(ids_path)
        if !endswith(ids_path,".ids")
            error("Expected a .ids path: $(ids_path)")
        end
        return replace(ids_path,r"\.ids$" => ".group.tsv")
    end

    function jsonl_path(ids_path)
        return replace(ids_path,r"\.ids$" => ".groups.jsonl.gz")
    end
    ####################################

    function load_groups(path)
        """ representative id => member ids, from a .groups.jsonl.gz file """
        groups = Dict{String,Vector{String}}()
        open_file_read(path,gzip=true) do file
            for line in eachline(file)
                info = JSON.parse(line)
                groups[info["representative_id"]] = info["group"]
            end
        end
        return groups
    end

    function write_group_metadata(;path,label,stage,threshold,n_input_objects,n_groups)
        open(metadata_path(path),"w") do file
            # columns: label, stage, threshold, n_input_objects, n_groups
            fields = [label,stage,threshold,n_input_objects,n_groups]
            println(file,join(fields,'\t'))
        end
    end

    function write_group_results(;path,label,stage,n_input_objects,n_groups,groups,total_groupsize_dict,distances_dict,threshold,
                                  merges_dict=nothing)

        write_group_metadata(
            path=path,
            label=label,
            stage=stage,
            threshold=threshold,
            n_input_objects=n_input_objects,
            n_groups=n_groups
        )

        open_file_write(path,gzip=true) do file
            for (representative_id,group) in groups
                group_info = Dict(
                    "label" => label,
                    "representative_id" => representative_id,
                    "group" => group,
                    "direct_group_size" => length(group),
                    "total_group_size" => total_groupsize_dict[representative_id],
                    "distances" => distances_dict[representative_id]
                )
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
            stage=Dict{String,Int}(),
            height=Dict{String,Float64}()
        )
        for line in eachline(group_meta_path(ids_path))
            id,size,spread,stage,height = split(line,'\t')
            info_dict.size[id] = parse(Int,size)
            info_dict.spread[id] = parse(Float64,spread)
            info_dict.stage[id] = parse(Int,stage)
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
        (info_dict.size, .spread, .stage, .height; see group_meta_path for the columns)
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
        return parse(Float64,split(line,"\t")[3])
    end

    function get_iteration(ids_path)
        return parse(Int,split(split(basename(ids_path),"iteration_")[end],'.')[1])
    end

    function write_milk_binaries(data_dict,groupsize_dict,ids_path;spread_dict=nothing,height_dict=nothing)
        open(ids_path,"w") do id_io
            open(binary_path(ids_path),"w") do binary_io
                open(group_meta_path(ids_path),"w") do group_meta_io
                    for (id,vec) in data_dict
                        spread = isnothing(spread_dict) ? 0.0 : spread_dict[id]
                        height = isnothing(height_dict) ? 0.0 : height_dict[id] # heights are computed only by neighbor joining
                        println(id_io,id)
                        write(binary_io,vec)
                        println(group_meta_io,join([id,groupsize_dict[id],spread,0,height],"\t")) # id, size, spread, stage, height
                    end
                end
            end
        end
    end

    """
    One input row in the space MILK groups in (squared Euclidean distance between rows = the metric's distance):
        euclidean:   unchanged
        cosine:      scaled to length 1/sqrt(2), so |x - y|^2 = 1 - cos(x,y)
        correlation: centered, then scaled the same way, so |x - y|^2 = 1 - pearson(x,y)
    nothing if the row cannot be normalized (all zero; for correlation, all values equal)
    """
    function normalize_row(vec,metric)
        if metric == "euclidean"
            return vec
        end
        x = Float64.(vec)
        if metric == "correlation"
            x .-= sum(x)/length(x)
        end
        len = sqrt(sum(abs2,x))
        if len <= sqrt(length(x))*eps(Float32)*maximum(abs,vec) # zero, or constant up to Float32 rounding
            return nothing
        end
        return Float32.(x ./ (len*sqrt(2)))
    end

    function convert_input_csv_to_binaries(csv_path,ids_path,metric)
        nan_count = 0
        zero_count = 0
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
                            vec = normalize_row(vec,metric)
                            if isnothing(vec)
                                zero_count += 1
                                continue
                            end
                            println(id_io,entry[1])
                            write(binary_io,vec)
                            println(group_meta_io,join([entry[1],1,0.0,0,0.0],"\t")) # id, size, spread, stage, height
                        end
                    end
                end
            end
        end
        if nan_count > 0
            @warn "Dropped $(nan_count) rows with missing values from $(csv_path)"
        end
        if zero_count > 0
            @warn "Dropped $(zero_count) rows that cannot be normalized for $(metric) distance (all zero, or constant for correlation) from $(csv_path)"
        end
    end

    function mv_milk_files(src_ids_path,dst_ids_path;force=false)
        """ moves .ids/.bin/.group.tsv """
        mv(src_ids_path,dst_ids_path;force=force)
        mv(binary_path(src_ids_path),binary_path(dst_ids_path);force=force)
        mv(group_meta_path(src_ids_path),group_meta_path(dst_ids_path);force=force)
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

    function open_milk_files(ids_path,mode)
        """ .ids/.bin/.group.tsv opened together """
        return (
            ids = open(ids_path,mode),
            bin = open(binary_path(ids_path),mode),
            group = open(group_meta_path(ids_path),mode)
        )
    end

    function close_milk_files(files)
        for io in files
            close(io)
        end
    end

    function final_cleanup(output_dir;keep_representatives=false)
        pathlist = [
            glob("*.ids",output_dir);
            glob("*.bin",output_dir);
            glob("*.group.tsv",output_dir)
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

    function prepare_milk_input(csv_path,label,metric)
        milk_input_dir = joinpath(dirname(csv_path),"$(label).input")
        file_label = replace(basename(csv_path),r"\.csv(\.gz)?$" => "")

        ids_path = joinpath(milk_input_dir,"$(file_label).ids")
        source_path = joinpath(milk_input_dir,"$(file_label).source")
        source = "$(filesize(csv_path)),$(mtime(csv_path)),$(metric)" # binaries are normalized for the metric

        if isfile(source_path) && read(source_path,String) == source && isfile(group_meta_path(ids_path)) &&
           length(split(readline(group_meta_path(ids_path)),'\t')) == 5
            @info "Using existing MILK binaries: $(ids_path)"
            return ids_path
        end

        @info "Converting input file to MILK binaries: $(ids_path)"
        @info "\tInput: $(csv_path)"
        @info "\tBinaries: $(milk_input_dir)"
        mkpath(milk_input_dir)
        tmp_ids_path = joinpath(milk_input_dir,"$(file_label).tmp_$(getpid()).ids")
        convert_input_csv_to_binaries(csv_path,tmp_ids_path,metric)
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
        binaries) and its groups (node id => member ids): each node's centroid, size and spread (mean squared distance of its
        objects to the centroid), plus its groups file (member distances to the centroid; threshold in the metadata).
        Stage: node_stage_dict for existing nodes, else stage.
        """
        previous_dict = Dict{String,Vector{Float32}}()
        previous_size_dict = Dict{String,Int}()
        previous_spread_dict = Dict{String,Float64}()
        for previous_ids_path in previous_ids_paths
            data_dict,info_dict = load_milk_binaries(previous_ids_path)
            merge!(previous_dict,data_dict)
            merge!(previous_size_dict,info_dict.size)
            merge!(previous_spread_dict,info_dict.spread)
        end

        total_size_dict = Dict{String,Int}()
        distances_dict = Dict{String,Vector{Float32}}()
        files = open_milk_files(ids_path,"w")
        for (id,members) in groups
            X_members = stack(Float64.(previous_dict[member]) for member in members) # m x members
            member_sizes = [previous_size_dict[member] for member in members]
            size = sum(member_sizes)
            centroid = X_members*member_sizes/size
            d = [sqrt(sum(abs2,X_members[:,k] .- centroid)) for k in eachindex(members)] # member centroid to node centroid
            spread = sum(member_sizes .* ([previous_spread_dict[member] for member in members] .+ d.^2))/size

            println(files.ids,id)
            write(files.bin,Float32.(centroid))
            # id, size, spread, stage, height; existing nodes keep their stage
            println(files.group,join([id,size,spread,get(node_stage_dict,id,stage),0.0],'\t'))

            total_size_dict[id] = size
            distances_dict[id] = Float32.(d)
        end
        close_milk_files(files)

        write_group_results(
            path=jsonl_path(ids_path),
            label=replace(basename(ids_path),r"(\.tmp)?\.ids$" => ""),
            stage="tree_level",
            n_input_objects=sum(values(total_size_dict)),
            n_groups=length(groups),
            groups=groups,
            total_groupsize_dict=total_size_dict,
            distances_dict=distances_dict,
            threshold=threshold
        )
    end
end