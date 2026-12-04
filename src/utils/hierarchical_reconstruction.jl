module HierarchicalReconstruction

    using Glob
    using JSON
    using Logging
    using Statistics
    using ..FileHandling: open_file_write,open_file_read,metadata_path

    export hierarchical_reconstruction

    function extract_iteration(path)
        iteration = replace(basename(path), ".gz" => "", ".groups.jsonl" => "")
        iteration = split(split(iteration,".")[end],"_")[end]
        return parse(Int,iteration)
    end

    @inline function get_spread(group_dict)
        """ group spread (inverse density) of members with respect to representative
        """
        return isempty(group_dict["distances"]) ? "" : string(round(mean(group_dict["distances"]); sigdigits=4))
    end

    @inline function get_specificity(group_dict)
        """ group specificity of members with respect to representative
        """
        return isempty(group_dict["specificity"]) ? "" : string(round(mean(group_dict["specificity"]); sigdigits=4))
    end


    function member_node_id(member,i,id_map,leaf_level,representative_id)
        """ node id of a member of a level-i group: the leaf itself at the first level, else its level-(i-1) node """
        if leaf_level
            return member
        end
        member_label = "$(member)|$(i-1)"
        if !haskey(id_map,member_label)
            error("Member $(member) of $(representative_id) not found at iteration $(i-1)")
        end
        return id_map[member_label]
    end

    """
    Edges from a level-i group to its members (edges: source, target, branch_length)
        without joins: one edge per member, no branch length
        with joins (neighbor joining): a vertex per intermediate join (representative_id.k, intermediate = true)
        and two edges per join with their branch lengths; the group's last join is the group itself
    returns the next free id
    """
    function write_group_edges(vertices_io,edges_io,group_dict,group_id,i,threshold,id_map,size_dict,id;leaf_level=false)
        representative_id = group_dict["representative_id"]
        if !haskey(group_dict,"joins") || isempty(group_dict["joins"])
            for member in group_dict["group"]
                println(edges_io,"$(group_id),$(member_node_id(member,i,id_map,leaf_level,representative_id)),")
            end
            return id
        end

        join_node_ids = Dict{String,String}() # intermediate join name -> node id
        for (parent,child_a,child_b,branch_a,branch_b) in group_dict["joins"]
            child_ids = String[]
            for child in (child_a,child_b)
                if haskey(join_node_ids,child)
                    push!(child_ids,join_node_ids[child])
                else
                    push!(child_ids,member_node_id(child,i,id_map,leaf_level,representative_id))
                end
            end

            if parent == representative_id
                parent_id = group_id
            else
                parent_id = "I$(id)"
                id += 1
                join_node_ids[parent] = parent_id
                size_dict[parent_id] = size_dict[child_ids[1]] + size_dict[child_ids[2]]
                fields = [parent_id,parent,2,size_dict[parent_id],i,threshold,"","","",true]
                println(vertices_io,join(fields,","))
            end
            println(edges_io,"$(parent_id),$(child_ids[1]),$(branch_a)")
            println(edges_io,"$(parent_id),$(child_ids[2]),$(branch_b)")
        end
        return id
    end

    function hierarchical_reconstruction(input_dir;pattern="*.groups.jsonl.gz")

        @info "Hierarchical reconstruction"
        flush(stdout)

        output_dir = joinpath(input_dir,"output")
        mkpath(output_dir) # exist_ok
        vertices_path = joinpath(output_dir,"vertices.csv.gz")
        edges_path = joinpath(output_dir,"edges.csv.gz")

        pathlist = sort(glob(pattern,input_dir))
        if length(pathlist) == 0
            error("No '$(pattern)' files found in directory: $(input_dir)")
        end

        id_map = Dict{String,String}()
        size_dict = Dict{String,Int}() # node id -> total size (number of leaves below it)
        id = 1
        open_file_write(vertices_path, gzip=true) do vertices_io
            open_file_write(edges_path, gzip=true) do edges_io
                println(vertices_io,"node_id,representative_id,direct_group_size,total_group_size,iteration,threshold,spread,specificity,resolution,intermediate")
                println(edges_io,"source,target,branch_length")

                groups_path = pathlist[1]
                i = extract_iteration(groups_path)+1
                threshold = split(readline(metadata_path(groups_path)),'\t')[4]
                open_file_read(groups_path,gzip=true) do file
                    for line in eachline(file)
                        group_dict = JSON.parse(line)
                        group_label = string(group_dict["representative_id"],"|",i)
                        id_map[group_label] = "I$(id)"
                        id += 1
                        group_id = id_map[group_label]

                        # instantiating leaves
                        for sample_id in group_dict["group"]
                            println(vertices_io,"$(sample_id),$(sample_id),1,1,0,0,,,0,false")
                            size_dict[sample_id] = 1
                        end
                        size_dict[group_id] = group_dict["total_group_size"]
                        id = write_group_edges(vertices_io,edges_io,group_dict,group_id,i,threshold,id_map,size_dict,id;leaf_level=true)
        
                        fields = [
                            group_id,
                            group_dict["representative_id"],
                            group_dict["direct_group_size"],
                            group_dict["total_group_size"],
                            i,
                            threshold,
                            get_spread(group_dict),
                            get_specificity(group_dict),
                            length(group_dict["distances"]), # resolution
                            false # intermediate
                        ]
                        println(vertices_io,join(fields,","))
                    end
                end

                for groups_path in pathlist[2:end]
                    i = extract_iteration(groups_path)+1
                    threshold = split(readline(metadata_path(groups_path)),'\t')[4]
                    open_file_read(groups_path,gzip=true) do file
                        for line in eachline(file)
                            group_dict = JSON.parse(line)
                            group_label = string(group_dict["representative_id"],"|",i)
                            id_map[group_label] = "I$(id)"
                            id += 1
                            group_id = id_map[group_label]

                            fields = [
                                group_id,
                                group_dict["representative_id"],
                                group_dict["direct_group_size"],
                                group_dict["total_group_size"],
                                i,
                                threshold,
                                get_spread(group_dict),
                                get_specificity(group_dict),
                                length(group_dict["distances"]), # resolution
                                false # intermediate
                            ]
                            println(vertices_io,join(fields,","))
                            size_dict[group_id] = group_dict["total_group_size"]
                            id = write_group_edges(vertices_io,edges_io,group_dict,group_id,i,threshold,id_map,size_dict,id)
                        end
                    end
                end
            end
        end
    end

end