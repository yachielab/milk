function main(args=parse_arguments())
    global_logger(ConsoleLogger(stdout,Logging.Info))
    validate_args(args)

    if args["mode"] == "stratify" # one array job of HPC mode
        batch_group_stratification_hpc_mode(input_dir=args["input-dir"],parameters_path=args["parameters"])
        return
    end

    @info "MILK"
    flush(stdout)
    input = args["mode"] == "placement" ? args["query"] : args["input"]
    label = isnothing(args["label"]) ? replace(basename(input),r"\.csv(\.gz)?$" => "") : args["label"]

    conversion_start = time()
    if args["mode"] == "incremental"
        milk_input_path = prepare_incremental_milk_input(abspath(input),args["stages"],label,args["metric"])
    else
        milk_input_path = prepare_milk_input(abspath(input),label,args["metric"])
    end
    conversion_time = round(time()-conversion_start,digits=2)
    if get(args,"convert-input-only",false)
        @info "Conversion complete (--convert-input-only): $(milk_input_path)"
        return
    end

    @info "Using $(nworkers()) worker(s) for distributed processing"
    log_args(args)
    if args["mode"] == "placement"
        check_query(abspath(args["reference"]),label,milk_input_path) # before the output directory is touched
    end
    output_dir = abspath(args["output-dir"])
    prepare_output_dir(output_dir,args["force-overwrite"])
    write_run_parameters(args,output_dir)

    if args["mode"] == "placement"
        times = run_placement(args,label,milk_input_path,output_dir)
    else
        times = run_tree(args,label,milk_input_path,output_dir)
    end
    times = merge((conversion=conversion_time,),times)
    @info "Runtime (seconds): $(join(["$(key) $(value)" for (key,value) in pairs(times)],"; ")); total $(round(sum(values(times)),digits=2))"
    @info "\tDone!"
    flush(stdout)
end

function prepare_output_dir(output_dir,force_overwrite)
    if isdir(output_dir)
        if !force_overwrite
            error("Output directory ($(output_dir)) already exists! Exiting.")
        end
        @warn "Output directory already exists! Overwriting."
        rm(output_dir,recursive=true)
    end
    mkpath(output_dir)
end

"""
Writes vertices and edges of the tree in tree_dir (unless --skip-reconstruction); returns the time taken
"""
function reconstruct_tree(tree_dir,args)
    start_time = time()
    if args["skip-reconstruction"]
        @info "Skipping cell hierarchy reconstruction."
    else
        @info "Reconstructing hierarchical graph..."
        hierarchical_reconstruction(tree_dir)
    end
    return round(time()-start_time,digits=2)
end

"""
Places the query objects (query_ids_path) onto the tree in reference_dir; the updated tree goes to output_dir, with the
reference's leaves and the query as its leaves (so it can be the next reference)
"""
function place_query(reference_dir,output_dir,label,query_ids_path,args;stage=0)
    query_label = replace(basename(query_ids_path),r"\.ids$" => "")
    reference_leaves_pathlist = sort(glob("$(label).leaves.*.ids",reference_dir))
    placement(reference_dir,output_dir,label,query_ids_path,reference_leaves_pathlist;
              query_label=query_label,stage=stage,seed=args["seed"],partition_size=args["partition-size"])
    for reference_leaves_path in reference_leaves_pathlist
        symlink_milk_files(reference_leaves_path,joinpath(output_dir,basename(reference_leaves_path)))
    end
    symlink_milk_files(query_ids_path,leaves_path(output_dir,label,query_label))
end

function check_query(reference_dir,label,query_ids_path)
    query_label = replace(basename(query_ids_path),r"\.ids$" => "")
    reference_leaves_pathlist = glob("$(label).leaves.*.ids",reference_dir)
    if isempty(reference_leaves_pathlist)
        error("No leaves ($(label).leaves.*.ids) in $(reference_dir); is it a MILK output directory for label '$(label)'?")
    end
    if isfile(leaves_path(reference_dir,label,query_label))
        error("'$(query_label)' is already placed in $(reference_dir); rename the query file.")
    end
    reference_leaf_ids = Set(reduce(vcat,[readlines(path) for path in reference_leaves_pathlist]))
    overlap = count(in(reference_leaf_ids),readlines(query_ids_path))
    if overlap > 0
        error("$(overlap) query ids are already leaves of the reference")
    end
end

function run_placement(args,label,query_ids_path,output_dir)
    reference_dir = abspath(args["reference"])
    placement_start = time()
    place_query(reference_dir,output_dir,label,query_ids_path,args)
    placement_time = round(time()-placement_start,digits=2)
    return (placement=placement_time,reconstruction=reconstruct_tree(output_dir,args))
end

"""
Recursive grouping of milk_input_path into the tree in tree_dir: each iteration partitions its objects and groups them, until
at most --sample-size objects remain; once at most --partition-size remain, the rest is done in memory
"""
function build_tree(milk_input_path,label,tree_dir,args)
    invariant_args = instantiate_invariant_args(args)
    invariant_args["output-dir"] = tree_dir

    representatives_path = milk_input_path
    i = 0
    n = countlines(representatives_path)
    while true
        if n <= args["partition-size"]
            recursive_processing_direct_execution(representatives_path=representatives_path,iteration=i,label=label,invariant_args=invariant_args)
            break
        end
        @info "Iteration: $i ($n objects)"
        flush(stdout)
        full_label = "$(label).iteration_$(lpad(string(i),8,'0'))"
        input_path = joinpath(tree_dir,"$(full_label).input.ids")
        symlink(representatives_path,input_path)
        symlink(binary_path(representatives_path),binary_path(input_path))
        symlink(group_meta_path(representatives_path),group_meta_path(input_path))
        representatives_path,_ = recursive_processing_framework(input_path=input_path,label=full_label,invariant_args=invariant_args)
        n = countlines(representatives_path)
        @info "\t$n objects after recursive iteration."
        i += 1
        if n <= args["sample-size"]
            break
        end
    end
    @info "\nCompleted recursive downsampling procedure."
    flush(stdout)

    final_cleanup(tree_dir;keep_representatives=args["keep-intermediate-files"])
    # leaves: the input objects of iteration 0 (placement onto this tree reads them)
    symlink_milk_files(milk_input_path,leaves_path(tree_dir,label,replace(basename(milk_input_path),r"\.ids$" => "")))
end

"""
De novo: one tree in output_dir. Incremental: the earliest stage's tree, then each later stage placed onto the tree of the
stage before it; every stage's tree goes to <output-dir>/stage_XXXXXXXX and the complete tree is linked at <output-dir>/output
"""
function run_tree(args,label,milk_input_path,output_dir)
    stage_lines = args["mode"] == "incremental" ? [split(line,'\t') for line in eachline(milk_input_path)] : nothing # stage, ids path, n objects
    stage_dir(stage) = joinpath(output_dir,"stage_$(lpad(stage,8,'0'))")

    tree_dir = output_dir
    if !isnothing(stage_lines)
        initial_stage = parse(Int,stage_lines[1][1])
        milk_input_path = String(stage_lines[1][2])
        tree_dir = stage_dir(initial_stage)
        @info "Incremental MILK: initial tree from stage $(initial_stage) ($(milk_input_path))"
        mkpath(tree_dir)
        write_run_parameters(args,tree_dir) # each stage's tree can be a placement reference
    end

    recursion_start = time()
    build_tree(milk_input_path,label,tree_dir,args)
    recursion_time = round(time()-recursion_start,digits=2)

    placement_start = time()
    if !isnothing(stage_lines)
        for (stage,stage_input_path,n_objects) in stage_lines[2:end]
            stage = parse(Int,stage)
            @info "Incremental MILK: placing stage $(stage) ($(n_objects) objects) onto the tree of stage $(stage-1)"
            flush(stdout)
            place_query(tree_dir,stage_dir(stage),label,String(stage_input_path),args;stage=stage)
            write_run_parameters(args,stage_dir(stage))

            # earlier stage: with --keep-intermediate-files its tree is reconstructed and kept whole; otherwise only its groups files stay
            if args["keep-intermediate-files"]
                reconstruct_tree(tree_dir,args)
            else
                final_cleanup(tree_dir)
            end
            tree_dir = stage_dir(stage)
        end
    end
    placement_time = round(time()-placement_start,digits=2)

    reconstruction_time = reconstruct_tree(tree_dir,args)
    if tree_dir != output_dir && !args["skip-reconstruction"] # incremental: the complete tree at <output-dir>/output
        symlink(joinpath(tree_dir,"output"),joinpath(output_dir,"output"))
    end
    return (recursion=recursion_time,placement=placement_time,reconstruction=reconstruction_time)
end