module GroupAggregation

    using Glob
    using Logging

    using ..FileHandling: metadata_path,binary_path,group_meta_path,cache_meta_path,cache_binary_path,mv_milk_files

    export group_aggregation

    function concatenate_files(;paths,concatenated_path)
        open(concatenated_path,"w") do io
            for path in paths
                write(io,read(path))
                rm(path)
            end
        end
    end

    function concatenating_aggregation(label,partition_dir,invariant_args)
        concat_representatives_path = joinpath(invariant_args["output-dir"],"$(label).concatenated.representatives.ids")
        representatives_paths = sort(glob("*.representatives.ids",partition_dir))
        concatenate_files(paths=representatives_paths,concatenated_path=concat_representatives_path)
        concatenate_files(paths=binary_path.(representatives_paths),concatenated_path=binary_path(concat_representatives_path))
        concatenate_files(paths=group_meta_path.(representatives_paths),concatenated_path=group_meta_path(concat_representatives_path))
        if isfile(cache_meta_path(first(representatives_paths)))
            concatenate_files(paths=cache_meta_path.(representatives_paths),concatenated_path=cache_meta_path(concat_representatives_path))
            concatenate_files(paths=cache_binary_path.(representatives_paths),concatenated_path=cache_binary_path(concat_representatives_path))
        end

        concat_groups_path = joinpath(invariant_args["output-dir"],"$(label).concatenated.groups.jsonl.gz")
        concatenate_files(paths=sort(glob("*.groups.jsonl.gz",partition_dir)),concatenated_path=concat_groups_path)
        concatenate_files(paths=sort(glob("*.groups.metadata.tsv",partition_dir)),concatenated_path=metadata_path(concat_groups_path))
        n_groups = sum(parse(Int,split(line,'\t')[6]) for line in eachline(metadata_path(concat_groups_path)); init=0)

        return concat_representatives_path,concat_groups_path,n_groups
    end

    """
    Concatenation of the partitioned grouping results into this iteration's representatives and groups files.
    """
    function group_aggregation(;label,partition_dir,invariant_args)
        n_partitions = length(glob("*.groups.jsonl.gz",partition_dir))
        concat_representatives_path,concat_groups_path,n_groups = concatenating_aggregation(label,partition_dir,invariant_args)
        @info "\t$n_groups groups after concatenation across $(n_partitions) partitioned results."
        flush(stdout)

        representatives_path = joinpath(invariant_args["output-dir"],"$(label).representatives.ids")
        groups_path = joinpath(invariant_args["output-dir"],"$(label).groups.jsonl.gz")

        mv_milk_files(concat_representatives_path,representatives_path)
        mv(concat_groups_path,groups_path)
        mv(metadata_path(concat_groups_path),metadata_path(groups_path))

        return representatives_path,groups_path
    end
end