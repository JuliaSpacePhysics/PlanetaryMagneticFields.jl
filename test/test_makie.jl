using CairoMakie
using GeoMakie
using PlanetaryMagneticFields
using Test
using Dates

@testset "plot_fieldmap! on existing GeoAxis" begin
    model = load_model("jrm09")
    fig = Figure()
    ax = GeoAxis(fig[1, 1]; dest = "+proj=moll")
    sf = plot_fieldmap!(ax, model; r = 1.0, nlat = 18, nlon = 36)
    @test sf isa Makie.AbstractPlot
end

@testset "plot_fieldmap returns FigureAxisPlot" begin
    model = load_model("jrm09")
    fap = plot_fieldmap(model; r = 1.0, nlat = 18, nlon = 36)
    @test fap isa Makie.FigureAxisPlot
    @test fap.figure isa Figure
    @test plot_fieldmap(IGRF(), Date(2020); nlat = 18, nlon = 36) isa Makie.FigureAxisPlot
    @test first(plot_fieldmap(Figure(), model; nlat = 18, nlon = 36)) isa Makie.AxisPlot
end

@testset "plot_fieldmap idx variants" begin
    using LinearAlgebra: norm
    model = load_model("jrm09")
    for idx in (1, 2, 3, norm, B -> hypot(B[2], B[3]))
        fap = plot_fieldmap(model; r = 1.0, nlat = 18, nlon = 36, idx)
        @test fap isa Makie.FigureAxisPlot
    end
end

@testset "plot_models with custom subset" begin
    models = [load_model("jrm09"), "Earth 2020" => at(IGRF(), Date(2020))]
    fig = plot_models(; r = 1.0, models, nlat = 18, nlon = 36)
    @test fig isa Figure
end

@testset "colour range" begin
    limits(name; kw...) = plot_fieldmap(load_model(name); kw...).plot.colorrange[]
    peak(name) = maximum(B -> abs(B[1]), fieldmap(load_model(name)).B)
    @test limits("jrm09")[2] ≈ peak("jrm09")
    mars_peak = peak("langlais2019")
    @test limits("langlais2019")[2] < mars_peak / 4
    @test all(limits("langlais2019"; colorrange = :full) .≈ (-mars_peak, mars_peak))
    @test limits("langlais2019"; colorrange = (-1, 1))[2] ≈ 1
    @test limits("jrm09"; idx = norm)[1] > 0
end
