module CLI
    
    using Logging
    using ArgParse

    export instantiate_invariant_args,log_args,parse_arguments,validate_args

    function parse_arguments()
        args = ArgParseSettings(description="A command-line tool to capture hierarchical relationships at scale.")
        add_arg_group(args, "Main arguments")
        @add_arg_table args begin
            "--input-path","-i" 
                arg_type = String
                required = true
                help = "CSV file (uncompressed or gzipped). First column corresponds to object IDs (e.g., cell barcode). No header"
            "--sample-size","-n"
                arg_type = Int
                default = 1
                help = "Sample size threshold for the number of groups required to stop the recursive grouping process. Recursion stops when the number of (representative) objects is less than or equal to this value."
            "--cache-size","-c"
                arg_type = Int
                default = 0
                help = "Maximum number of cached cells per group in addition to its representative, used for averaged group distances. 0 disables caching."
            "--partition-size","-p"
                arg_type = Int
                default = 10000
                help = "Target (approximate) rows per partition (including cached cells when caching). Similarity-aware partitioning built using hierarchical k-means."
            "--merge-threshold","-M"
                arg_type = Int
                default = 10000
                help = "Threshold of when to carry out an additional merging stratification process (if exceeded, basic concatenation to join partitioned groups)"
            "--metric","-m"
                arg_type = String
                default = "euclidean"
                help = "Distance metric for pairwise comparisons. Permissible values: {'cosine','euclidean','manhattan','hamming','jaccard','correlation'}. Threshold bounds across partition merges are exact for true metrics (euclidean, manhattan, hamming, jaccard); cosine and correlation can exceed them slightly."
            "--label","-l"
                arg_type = String
                default = nothing
                help = "Specify string label for file names."
            "--batch-size","-b"
                arg_type = Int
                default = 50
                help = "Number of partitioned input files per job [HPC mode], and number of random samples (each about '--partition-size' rows) used to determine the percentile threshold [all modes]."
            "--percentile","-t"
                arg_type = Float64
                default = 1.0
                help = "Threshold for stratification process to group cells."
            "--threads","-T"
                arg_type = Int
                default = 1
                help = "Number of distributed processes for computing pairwise comparisons. (TODO change to n_cpus)"
            "--seed","-r"
                arg_type = Int
                default = 21
                help = "Random seed."
            "--linkage"
                arg_type = String
                default = "ward"
                help = "Grouping linkage. Permissible values: {'medoid','ward','average','nj'}. 'ward', 'average' (UPGMA) and 'nj' (sequential unweighted neighbor joining) require '--metric euclidean', ignore '--cache-size', and work on squared Euclidean distance; 'ward' and 'average' thresholds are reported as its square root, 'nj' thresholds are on the NJ criterion Q."
            "--size-weighted"
                action = :store_true
                help = "[medoid linkage only] Weight group distances by sqrt(2*n_i*n_j/(n_i+n_j)), the square root of Ward's size factor. Pair with '--cache-size' >= 24 for best results."
            "--verbose"
                action = :store_true
                help = "Amount of information written to standard out/err."
            "--force-overwrite"
                action = :store_true
                help = "Overwrite output directory if it already exists."
            "--skip-reconstruction"
                action = :store_true
                help = "Only perform hierarchical grouping/downsampling phase and NOT the additional step of reconstructing vertices and edges table for graph structure."
            "--convert-input-only"
                action = :store_true
                help = "Convert the input CSV to MILK's binary format (.ids/.bin/.group.tsv next to the CSV) and exit."
            "--incremental-path"
                arg_type = String
                default = nothing
                help = "Tab-separated table of object ID and integer stage (no header). Converts the input into one set of binaries per stage and builds the tree incrementally, stage by stage in increasing order."
            "--reference-dir"
                arg_type = String
                default = nothing
                help = "Placement mode: place the input (query) objects onto the MILK tree in this directory ('--label' names it). The updated tree is written to '--output-dir'."
            "--keep-intermediate-files"
                action = :store_true
                help = "Keep per-iteration binaries (.ids/.bin/.group.tsv, caches)."
            "--output-dir","-o"
                arg_type = String
                default = "./milk.out"
                help = "Directory to write intermediate and output files."
        end

        add_arg_group(args,"[High-Performance Computing mode] Cluster computing for large-scale MILK runs")
        @add_arg_table args begin
            "--hpc-mode"
                action = :store_true
                help = "Activate HPC mode for MILK execution. If this flag is not specified, all [HPC mode] arguments will be ignored."
            "--job-scheduler"
                arg_type = String
                default = nothing
                help = "[HPC mode] Job scheduler to distribute partitioned batches of stratification processes. Supported schedulers: {'slurm','sge'}"
            "--job-account"
                arg_type = String
                default = nothing
                help = "[HPC mode] Account name associated with account (only for SLURM job scheduler)."
            "--job-name"
                arg_type = String
                default = "milk"
                help = "[HPC mode] Job names"
            "--job-memory"
                arg_type = Int
                default = 4
                help = "[HPC mode] Memory of jobs (in gigabytes)."
            "--job-time"
                arg_type = String
                default = "24:00:00"
                help = "[HPC mode] Allotted time for jobs (only for SLURM job scheduler)."
            "--environment-path"
                arg_type = String
                default = nothing
                help = "[HPC mode] Bash script to set up environment in submitted jobs."
        end

        add_arg_group(args,"[for INTERNAL calls only] distributed batch group stratification")
        @add_arg_table args begin
            "--group-stratification-mode"
                action = :store_true
            "--stratification-input-dir"
                arg_type = String
            "--stratification-parameters"
                arg_type = String
        end

        return parse_args(args)
    end

    function instantiate_invariant_args(args)
        invariant_args = Dict(
            "batch-size"       => args["batch-size"],
            "sample-size"      => args["sample-size"],
            "cache-size"       => args["cache-size"],
            "partition-size"   => args["partition-size"],
            "merge-threshold"  => args["merge-threshold"],
            "percentile"       => args["percentile"],
            "metric"           => args["metric"],
            "linkage"          => args["linkage"],
            "seed"             => args["seed"],
            "threads"          => args["threads"],
            "job-scheduler"    => args["job-scheduler"],
            "job-account"      => args["job-account"],
            "job-name"         => args["job-name"],
            "job-time"         => args["job-time"],
            "job-memory"       => args["job-memory"],
            "keep-intermediate-files" => args["keep-intermediate-files"],
            "environment-path" => isnothing(args["environment-path"]) ? nothing : abspath(args["environment-path"]),
            "verbose"          => args["verbose"],
            "output-dir"       => abspath(args["output-dir"]),
            "hpc-mode"         => args["hpc-mode"],
            "size-weighted"    => args["size-weighted"]
        )
        return invariant_args
    end

    function log_args(args)
        @info "Parsed Arguments:"
        for (key,value) in args
            if startswith(key,"stratification-") continue end
            @info "  $(key): $(value)"
        end
        @info "=========="
        flush(stdout)
    end 

    function validate_args(args)
        if args["hpc-mode"]
            supported_job_schedulers = Set{String}(["slurm","sge"])
            if !(args["job-scheduler"] in supported_job_schedulers)
                error("$(args["job-scheduler"]) is either invalid or not supported.")
            end
            if args["job-scheduler"] == "slurm"
                if isnothing(args["job-account"])
                    error("A job account name is required for SLURM execution.")
                end
            end
            if (isnothing(args["environment-path"]) || !isfile(args["environment-path"]))
                error("A bash script to initialize environmental variables in submitted jobs is required!")
            end
        end
        if args["group-stratification-mode"]
            if (isnothing(args["stratification-input-dir"]) || !isdir(args["stratification-input-dir"]))
                error("Invalid '--stratification-input-dir' specified ($(args["stratification-input-dir"])).")
            end
            if (isnothing(args["stratification-parameters"]) || !isfile(args["stratification-parameters"]))
                error("Invalid '--stratification-parameters' specified ($(args["stratification-parameters"])).")
            end
        end
        if !(args["linkage"] in ("medoid","ward","average","nj"))
            error("Invalid '--linkage' specified ($(args["linkage"])).")
        end

        centroid_linkage = args["linkage"] == "ward" || args["linkage"] == "average" || args["linkage"] == "nj"
        if centroid_linkage && args["metric"] != "euclidean"
            error("$(args["linkage"]) linkage requires '--metric euclidean' (got $(args["metric"])).")
        end
        if args["cache-size"] < 0
            error("'--cache-size' must be >= 0 (got $(args["cache-size"])).")
        end

        if !isnothing(args["incremental-path"])
            if !isfile(args["incremental-path"])
                error("Invalid '--incremental-path' specified ($(args["incremental-path"])).")
            end
            if args["linkage"] != "ward"
                error("'--incremental-path' requires '--linkage ward' (got $(args["linkage"])).")
            end
        end
    
        if !isnothing(args["reference-dir"])
            if !isdir(args["reference-dir"])
                error("Invalid '--reference-dir' specified ($(args["reference-dir"])).")
            end
            if isnothing(args["label"])
                error("Placement ('--reference-dir') requires '--label' (the reference tree's label).")
            end
            if abspath(joinpath(args["reference-dir"],"")) == abspath(joinpath(args["output-dir"],""))
                error("'--output-dir' must differ from '--reference-dir'.")
            end
            if args["hpc-mode"] || !isnothing(args["incremental-path"])
                error("Placement ('--reference-dir') supports neither '--hpc-mode' nor '--incremental-path'.")
            end
        end

        if centroid_linkage && args["cache-size"] > 0
            @warn "$(args["linkage"]) linkage does not use the cache; ignoring '--cache-size $(args["cache-size"])' and setting it to 0."
            args["cache-size"] = 0
        end
        if centroid_linkage && args["size-weighted"]
            @warn "$(args["linkage"]) linkage already weights by group size; ignoring '--size-weighted'."
            args["size-weighted"] = false
        end
    end


end
