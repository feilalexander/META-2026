using Mimi
using DataFrames, CSV
countries = CSV.read("../data/pattern-scaling.csv", DataFrame).Country
include("lib/gdppc.jl")

function test_model()
    m = Model()

    set_dimension!(m, :time, collect(2010:2200))
    set_dimension!(m, :country, countries)
    set_dimension!(m, :region, unique(gdps_ssp.REGION_SHORT))
    set_dimension!(m, :monsoonsteps, 35)
    set_dimension!(m, :gridcell, 416) # Amazon gridcells in data/amazon_risk_maps

    return m
end
