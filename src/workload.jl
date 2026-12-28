using PrecompileTools: @compile_workload

@compile_workload begin
    model = load_model("jrm09")
    model(SphericalPoint(S3RH, 1.5, 1.0, 0.0))
end
