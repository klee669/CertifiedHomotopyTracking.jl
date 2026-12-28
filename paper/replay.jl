import CertifiedHomotopyTracking as CH
using Symbolics, Nemo, LinearAlgebra, SHA

BLAS.set_num_threads(1)
@assert pkgversion(CH) == v"2.1.0"
@assert Threads.nthreads() == BLAS.get_num_threads() == 1
const C = AcbField(256)
const inputdir = joinpath(@__DIR__, "inputs")
const results = "replay"
const modes = (:lazy, :eager)

function check(input, start, file)
    readtime = @timed CH.load_certificate(input, file)
    w = readtime.value
    v = @timed CH.verify_certificate(input, start, w)
    return readtime, v
end

function paired(io, tag, id, rep, input, start, files)
    order = isodd(id+rep) ? reverse(modes) : modes
    records = NamedTuple[]
    for (pos, mode) in enumerate(order)
        path = "witness/$tag-$id-$mode.wit"
        B, nodes, digest = files[(id,mode)]
        @assert bytes2hex(sha256(read(path))) == digest
        GC.gc()
        t, v = check(input, start, path)
        r = v.value
        if r.success
            @assert (r.tubes,r.nodes,r.links)==(B,nodes,B-1) && r.max_q < 1
            @assert !isempty(r.endpoint_region)
        end
        push!(records, (;mode,pos,r,load=t.time,seconds=v.time,
                        load_alloc=t.bytes,alloc=v.bytes,gc=v.gctime,jit=v.compile_time))
    end
    a,b = (x.r for x in records)
    match = if !a.success || !b.success
        "unchecked"
    elseif all(isequal.(a.endpoint_region,b.endpoint_region))
        "equal"
    elseif all(Nemo.overlaps.(a.endpoint_region,b.endpoint_region))
        "overlap"
    else
        "disjoint"
    end
    for x in records
        r = x.r
        println(io, join((tag,id,rep,x.mode,x.pos,r.status,r.tubes,r.nodes,r.links,
            r.failed_tube,r.max_q,match,x.load,x.seconds,x.load_alloc,x.alloc,x.gc,x.jit), '\t'))
    end
    flush(io)
    @assert a.success && b.success && match == "equal" (tag, id, rep, match)
end

function run_case(tag, input, files)
    lines = readlines(joinpath(inputdir,tag,"roots.txt"))
    ids = sort([id for (id,mode) in keys(files) if mode == :lazy])
    @assert !isempty(ids) && length(files)==2*length(ids)
    @assert precision(input.system.CC)==256
    open(joinpath(results,"$tag.tsv"),"w") do io
        println(io, "system\troot\tround\tmode\tpos\tstatus\tB\tnodes\tlinks\tfailed_tube\tq\tendpoint\tload\tseconds\tload_alloc\talloc\tgc\tjit")
        for id in ids
            start = Base.include_string(Main,lines[id])
            for rep in (id==first(ids) ? (0,1,2) : (1,2))
                Base.invokelatest(paired,io,tag,id,rep,input,start,files)
            end
        end
    end
end

function main()
    groups = Dict{String,Dict{Tuple{Int,Symbol},Tuple{Int,Int,String}}}()
    for line in readlines(joinpath(results,"files.tsv"))[2:end]
        _,tag,i,mode,B,nodes,_,_,digest = split(line,'\t')
        files = get!(() -> Dict{Tuple{Int,Symbol},Tuple{Int,Int,String}}(),groups,tag)
        files[(parse(Int,i),Symbol(mode))] = (parse(Int,B),parse(Int,nodes),String(digest))
    end
    for tag in sort(collect(keys(groups)))
        println("System: ",tag)
        flush(stdout)
        sys = Base.include(Main,joinpath(inputdir,tag,"system.jl"))
        input = Base.invokelatest(CH.PolynomialInput,sys)
        Base.invokelatest(run_case,tag,input,groups[tag])
        println("Finished ",tag)
        flush(stdout)
    end
end
main()
