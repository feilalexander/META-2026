# Loss of local ecosystem services in the Amazon (Lapola et al. 2018), as in the Methods draft:
#   Phi(t)   = CO2_AMAZ_cumm(t) / max_CO2_AMAZ       share of the Amazon carbon released
#   L(t)     = v_forest * A_AMAZ * Phi(t)            loss in the whole basin, 2010 USD per year
#   L_c(t)   = omega_c * L(t)                        loss in country c
# The loss factor D_ESS,c(t) = 1 - L_c(t) / (C_c(t) * N_c(t)) is calculated in Utility.jl,
# because META calculates the population N_c(t) there.

# ── Values you may want to change ─────────────────────────────────────────────
# v_forest: value of the forest per hectare and year, without carbon storage. 869 is in 2015 USD
# (Lapola et al. 2018). The US GDP deflator (2010 = 89.632, 2015 = 97.316) converts it to 2010 USD: 800.4.
const FOREST_SERVICE_VALUE = 869 * 89.632 / 97.316
# Forest area of the Amazon basin in hectares
const AMAZON_FOREST_AREA = 539_092_100.0
# Amazon forest area per country in 1000 ha, 2015 (Sabogal 2018, Table 1). Bolivia is blank in that table:
# 40,799 is the total minus the other seven countries. To change the countries, edit this list.
const AMAZON_FOREST_COUNTRIES = Dict("BRA" => 342_809, "PER" => 70_544, "COL" => 41_437,
                                     "BOL" => 40_799, "ECU" => 9_380)
# Amazon forest area of all eight countries, in the same table. The other three are Guyana, Suriname, and Venezuela.
const AMAZON_FOREST_TOTAL = 543_964
# Share of the Amazon forest per country, omega_c. The five shares sum to 0.928, because the loss in the
# other three countries is left out.
const AMAZON_FOREST_SHARES = Dict(iso => area / AMAZON_FOREST_TOTAL for (iso, area) in AMAZON_FOREST_COUNTRIES)
# ──────────────────────────────────────────────────────────────────────────────

@defcomp AmazonServices begin
    # Variables
    released_share = Variable(index=[time]) # Phi(t)
    loss = Variable(index=[time, country], unit="2010 USD") # L_c(t) per year

    # Parameters
    cum_CO2_AMAZ = Parameter(index=[time], unit="GtCO2")
    max_CO2_AMAZ = Parameter(unit="GtCO2")
    forest_value = Parameter(unit="2010 USD") # v_forest, per hectare and year
    forest_area = Parameter(unit="ha") # A_AMAZ
    forest_share = Parameter(index=[country]) # omega_c, 0 for countries without a share

    function run_timestep(pp, vv, dd, tt)
        vv.released_share[tt] = min(pp.cum_CO2_AMAZ[tt] / pp.max_CO2_AMAZ, 1)
        for cc in dd.country
            vv.loss[tt, cc] = pp.forest_share[cc] * pp.forest_value * pp.forest_area * vv.released_share[tt]
        end
    end
end

function addAmazonServices(model, calibration; before=nothing, after=nothing)
    services = add_comp!(model, AmazonServices, before=before, after=after)
    # the same maximum Amazon carbon as in AmazonDieback.jl
    params = CSV.read("../data/AMAZparams.csv", DataFrame)
    services[:max_CO2_AMAZ] = params[params.Calibration .== calibration, "CO2_AMAZ max (GtCO2)"][1]
    services[:forest_value] = FOREST_SERVICE_VALUE
    services[:forest_area] = AMAZON_FOREST_AREA
    services[:forest_share] = [get(AMAZON_FOREST_SHARES, String(iso), 0.0) for iso in dim_keys(model, :country)]

    services
end
