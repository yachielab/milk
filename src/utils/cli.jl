module CLI

    using JSON
    using Logging
    using ArgParse

    export instantiate_invariant_args,
           log_args,
           parse_arguments,
           validate_args,
           write_run_parameters,
           read_run_parameters

    const DESCRIPTION = "A command-line tool to capture hierarchical relationships at scale."
    const MODES = ("placement","incremental","stratify") # first argument; anything else is a de novo run

    ########## argument groups shared across modes ##########
    function add_grouping_args!(settings;linkage=true)
        add_arg_group(settings,"Grouping")
        @add_arg_table settings begin
            "--metric","-m"
                arg_type = String
                default = "euclidean"
                help = "Distance metric. Permissible values: {'euclidean','cosine','correlation'}. 'cosine' and 'correlation' rows are normalized at conversion (centered first for 'correlation') to length 1/sqrt(2), so squared Euclidean distance equals the cosine or correlation distance; rows that cannot be normalized (zero, or constant for correlation) are dropped."
            "--percentile","-t"
                arg_type = Float64
                default = 1.0
                help = "Percentile of pairwise costs used as the grouping threshold of each iteration."
            "--sample-size","-n"
                arg_type = Int
                default = 1
                help = "Recursion stops once the number of objects is at most this value."
            "--partition-size","-p"
                arg_type = Int
                default = 10000
                help = "Target (approximate) rows per partition. Similarity-aware partitioning built using hierarchical k-means."
            "--batch-size","-b"
                arg_type = Int
                default = 50
                help = "Number of random samples (each about '--partition-size' rows) used to determine the percentile threshold, and partitioned files per job [HPC mode]."
            "--keep-intermediate-files"
                action = :store_true
                help = "Keep per-iteration binaries (.ids/.bin/.group.tsv)."
            "--convert-input-only"
                action = :store_true
                help = "Convert the input CSV to MILK's binary format (.ids/.bin/.group.tsv next to the CSV) and exit."
        end
        if linkage
            @add_arg_table settings begin
                "--linkage"
                    arg_type = String
                    default = "ward"
                    help = "Grouping linkage. Permissible values: {'ward','average','nj'}. 'ward', 'average' (UPGMA) and 'nj' (sequential unweighted neighbor joining) work on squared Euclidean distance between centroids; 'ward' and 'average' thresholds are reported as its square root, 'nj' thresholds are on the NJ criterion Q minus a term shared by all pairs."
            end
        end
    end

    function add_run_args!(settings)
        add_arg_group(settings,"Run")
        @add_arg_table settings begin
            "--output-dir","-o"
                arg_type = String
                default = "./milk.out"
                help = "Directory to write intermediate and output files."
            "--threads","-T"
                arg_type = Int
                default = 1
                help = "Number of distributed processes."
            "--seed","-r"
                arg_type = Int
                default = 21
                help = "Random seed."
            "--force-overwrite"
                action = :store_true
                help = "Overwrite output directory if it already exists."
            "--skip-reconstruction"
                action = :store_true
                help = "Skip writing the vertices and edges tables of the tree."
            "--verbose"
                action = :store_true
                help = "Amount of information written to standard out/err."
        end
    end

    function add_hpc_args!(settings)
        add_arg_group(settings,"[HPC mode] Cluster computing for large-scale MILK runs")
        @add_arg_table settings begin
            "--hpc-mode"
                action = :store_true
                help = "Distribute partitioned batches as array jobs. Without this flag, all [HPC mode] arguments are ignored."
            "--job-scheduler"
                arg_type = String
                default = nothing
                help = "[HPC mode] Job scheduler. Supported: {'slurm','sge'}"
            "--job-account"
                arg_type = String
                default = nothing
                help = "[HPC mode] Account name (SLURM only)."
            "--job-name"
                arg_type = String
                default = "milk"
                help = "[HPC mode] Job names."
            "--job-memory"
                arg_type = Int
                default = 4
                help = "[HPC mode] Memory of jobs (in gigabytes)."
            "--job-time"
                arg_type = String
                default = "24:00:00"
                help = "[HPC mode] Allotted time for jobs (SLURM only)."
            "--environment-path"
                arg_type = String
                default = nothing
                help = "[HPC mode] Bash script to set up the environment in submitted jobs."
        end
    end

    ########## one settings table per mode ##########
    function build_settings()
        settings = ArgParseSettings(prog="milk",description=DESCRIPTION,
            epilog="Other modes: 'milk placement --help' (place query objects onto a tree), 'milk incremental --help' (build a tree stage by stage).")
        add_arg_group(settings,"Input")
        @add_arg_table settings begin
            "--input","-i"
                arg_type = String
                required = true
                help = "CSV file (uncompressed or gzipped). First column: object IDs (e.g., cell barcode). No header."
            "--label","-l"
                arg_type = String
                default = nothing
                help = "Label for file names (default: input file name)."
        end
        add_grouping_args!(settings)
        add_run_args!(settings)
        add_hpc_args!(settings)
        return settings
    end

    function placement_settings()
        settings = ArgParseSettings(prog="milk placement",description="Place query objects onto an existing MILK tree; the updated tree is written to '--output-dir'.")
        add_arg_group(settings,"Input")
        @add_arg_table settings begin
            "--reference","-R"
                arg_type = String
                required = true
                help = "MILK output directory of the reference tree."
            "--query","-q"
                arg_type = String
                required = true
                help = "CSV file of query objects (same format and features as the reference input)."
            "--label","-l"
                arg_type = String
                required = true
                help = "Label of the reference tree."
            "--partition-size","-p"
                arg_type = Int
                default = 10000
                help = "Target (approximate) query objects per placement partition."
        end
        add_run_args!(settings)
        return settings
    end

    function incremental_settings()
        settings = ArgParseSettings(prog="milk incremental",description="Build the tree from the earliest stage, then place each later stage onto the tree of the stage before it (Ward linkage).")
        add_arg_group(settings,"Input")
        @add_arg_table settings begin
            "--input","-i"
                arg_type = String
                required = true
                help = "CSV file (uncompressed or gzipped). First column: object IDs. No header."
            "--stages","-s"
                arg_type = String
                required = true
                help = "Tab-separated table of object ID and stage (any real number; no header). Stages are built in increasing order."
            "--label","-l"
                arg_type = String
                default = nothing
                help = "Label for file names (default: input file name)."
        end
        add_grouping_args!(settings;linkage=false)
        add_run_args!(settings)
        add_hpc_args!(settings)
        return settings
    end

    function stratify_settings() # internal: one array job of HPC mode (see hpc.jl)
        settings = ArgParseSettings(prog="milk stratify",description="[internal] Group stratification of one batch of partitions.")
        @add_arg_table settings begin
            "--input-dir"
                arg_type = String
                required = true
            "--parameters"
                arg_type = String
                required = true
            "--threads","-T"
                arg_type = Int
                default = 1
        end
        return settings
    end

    function parse_arguments(arguments=ARGS)
        mode = (!isempty(arguments) && arguments[1] in MODES) ? arguments[1] : "build"
        if mode == "build"
            args = parse_args(arguments,build_settings())
        else
            settings = mode == "placement" ? placement_settings() : mode == "incremental" ? incremental_settings() : stratify_settings()
            args = parse_args(arguments[2:end],settings)
        end
        if isnothing(args) # --help
            exit(0)
        end
        args["mode"] = mode
        if mode == "placement" # queries are normalized as the reference tree's input was
            args["linkage"] = "ward" # placement extends Ward trees only; recorded so the updated tree can be the next reference
            args["metric"] = "euclidean"
            if isdir(args["reference"]) # otherwise validate_args reports it
                metric = get(read_run_parameters(abspath(args["reference"])),"metric",nothing)
                if isnothing(metric)
                    @warn "No milk_run_parameters.json in $(args["reference"]); assuming '--metric euclidean'"
                else
                    args["metric"] = metric
                end
            end
        elseif mode == "incremental"
            args["linkage"] = "ward"
        end
        return args
    end

    function instantiate_invariant_args(args)
        invariant_args = Dict(
            "batch-size"       => args["batch-size"],
            "sample-size"      => args["sample-size"],
            "partition-size"   => args["partition-size"],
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
            "hpc-mode"         => args["hpc-mode"]
        )
        return invariant_args
    end

    function log_args(args)
        @info "Parsed Arguments:"
        for (key,value) in args
            @info "  $(key): $(value)"
        end
        @info "=========="
        flush(stdout)
    end

    run_parameters_path(output_dir) = joinpath(output_dir,"milk_run_parameters.json")

    """
    Every parameter of the run, written to <output-dir>/milk_run_parameters.json, plus the MILK version and the start time
    """
    function write_run_parameters(args,output_dir)
        parameters = Dict{String,Any}(args)
        parameters["version"] = string(pkgversion(parentmodule(@__MODULE__)))
        parameters["started"] = round(Int,time())
        open(run_parameters_path(output_dir),"w") do io
            JSON.print(io,parameters,4)
        end
    end

    """ parameter => value from a run's milk_run_parameters.json; empty if the run has none """
    function read_run_parameters(output_dir)
        path = run_parameters_path(output_dir)
        return isfile(path) ? JSON.parsefile(path) : Dict{String,Any}()
    end

    function validate_args(args)
        mode = args["mode"]
        if mode == "stratify"
            if !isdir(args["input-dir"])
                error("Invalid '--input-dir' specified ($(args["input-dir"])).")
            end
            if !isfile(args["parameters"])
                error("Invalid '--parameters' specified ($(args["parameters"])).")
            end
            return
        end

        if !(args["metric"] in ("euclidean","cosine","correlation"))
            error("Invalid '--metric' specified ($(args["metric"])).")
        end

        if mode == "placement"
            if !isdir(args["reference"])
                error("Invalid '--reference' specified ($(args["reference"])).")
            end
            if abspath(joinpath(args["reference"],"")) == abspath(joinpath(args["output-dir"],""))
                error("'--output-dir' must differ from '--reference'.")
            end
            reference_linkage = get(read_run_parameters(abspath(args["reference"])),"linkage","ward")
            if reference_linkage != "ward"
                error("Placement needs a Ward tree; $(args["reference"]) was built with '--linkage $(reference_linkage)'.")
            end
            return
        end

        if mode == "incremental" && !isfile(args["stages"])
            error("Invalid '--stages' specified ($(args["stages"])).")
        end
        if !(args["linkage"] in ("ward","average","nj"))
            error("Invalid '--linkage' specified ($(args["linkage"])).")
        end
        if args["hpc-mode"]
            if !(args["job-scheduler"] in ("slurm","sge"))
                error("$(args["job-scheduler"]) is either invalid or not supported.")
            end
            if args["job-scheduler"] == "slurm" && isnothing(args["job-account"])
                error("A job account name is required for SLURM execution.")
            end
            if isnothing(args["environment-path"]) || !isfile(args["environment-path"])
                error("A bash script to initialize environmental variables in submitted jobs is required!")
            end
        end
    end

end