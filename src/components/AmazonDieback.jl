@defcomp AmazonDieback begin
    # Variables
    p_AMAZ = Variable(index=[time])
    I_AMAZ = Variable{Bool}(index=[time])
    CO2_AMAZ = Variable(index=[time], unit="GtCO2")
    cum_CO2_AMAZ = Variable(index=[time], unit="GtCO2")
    tipping_share = Variable(index=[time])

    # Parameters
    T_AT = Parameter(index=[time], unit="degC")
    probmult = Parameter(index=[time])
    #Updated Parameters
    use_amazon_gridcells = Parameter{Bool}()
    AMAZ_deforestation = Parameter{Bool}()
    AMAZ_scenario = Parameter{String}()

    uniforms = Parameter(index=[time])
    b_AMAZ = Parameter(unit="1/degC")
    max_CO2_AMAZ = Parameter(unit="GtCO2")
    Delta_AMAZ = Parameter(unit="year")

    function run_timestep(pp, vv, dd, tt)
        # Calculate probability of triggering
        
        ## Determine if Amazon dieback is triggered
        if is_first(tt) #if its the first one
            if pp.use_amazon_gridcells #if we are using the gridcell data
                if gettime(tt) <= 2150 #if we are not past the end of the gridcell data
                    tipping_years = extract_tipping_years(pp.AMAZ_scenario, pp.probmult[tt], pp.AMAZ_deforestation) 
                    vv.tipping_share[tt] = extract_tipping_share(tipping_years, gettime(tt)) #get the tipping share for the current year
                else #else the tipping share is 0. 
                    vv.tipping_share[tt] = 0.0
                end
                vv.CO2_AMAZ[tt] = vv.tipping_share[tt] * pp.max_CO2_AMAZ / pp.Delta_AMAZ
                vv.cum_CO2_AMAZ[tt] = vv.CO2_AMAZ[tt]
                vv.p_AMAZ[tt] = vv.cum_CO2_AMAZ[tt] / pp.max_CO2_AMAZ #the probability of tipping is updated based on cummulative emmissions
                vv.I_AMAZ[tt] = (pp.uniforms[tt] < vv.p_AMAZ[tt])
            else
                vv.p_AMAZ[tt] = min((1 - exp(-pp.b_AMAZ * max(0, pp.T_AT[tt]-1)))*pp.probmult[tt], 1)
                vv.I_AMAZ[tt] = pp.uniforms[tt] < vv.p_AMAZ[tt] #calculate whether tipping has been triggered
                #calculate CO2 release
                vv.CO2_AMAZ[tt] = vv.I_AMAZ[tt] ? pp.max_CO2_AMAZ / pp.Delta_AMAZ : 0
                vv.cum_CO2_AMAZ[tt] = vv.CO2_AMAZ[tt] #the first year's CO2 emissions are that year's cummulative emissions
            end
        else #if its not the first timestep
            # Calculate CO2 release
            if pp.use_amazon_gridcells #if we use the gridcells
                if gettime(tt) < 2150 #if we are not past the end of the gridcell data
                    tipping_years = extract_tipping_years(pp.AMAZ_scenario, pp.probmult[tt], pp.AMAZ_deforestation)
                    vv.tipping_share[tt] = extract_tipping_share(tipping_years, gettime(tt))
                else
                    vv.tipping_share[tt] = 0.0
                end
                
                vv.CO2_AMAZ[tt] = vv.tipping_share[tt] * pp.max_CO2_AMAZ / pp.Delta_AMAZ
                vv.cum_CO2_AMAZ[tt] = vv.cum_CO2_AMAZ[tt-1] + vv.CO2_AMAZ[tt]
                vv.p_AMAZ[tt] = vv.cum_CO2_AMAZ[tt] / pp.max_CO2_AMAZ
                vv.I_AMAZ[tt] = vv.I_AMAZ[tt-1] || (pp.uniforms[tt] < vv.p_AMAZ[tt])
            else
                vv.p_AMAZ[tt] = min((1 - exp(-pp.b_AMAZ * max(0, pp.T_AT[tt]-1)))*pp.probmult[tt], 1)
                vv.I_AMAZ[tt] = vv.I_AMAZ[tt-1] || (pp.uniforms[tt] < vv.p_AMAZ[tt])
                vv.CO2_AMAZ[tt] = (vv.I_AMAZ[tt] && vv.cum_CO2_AMAZ[tt-1] < pp.max_CO2_AMAZ - 0.01) ?
                pp.max_CO2_AMAZ / pp.Delta_AMAZ : 0
                vv.cum_CO2_AMAZ[tt] = vv.cum_CO2_AMAZ[tt-1] + vv.CO2_AMAZ[tt]
            end
        end
    end
end

function addAmazonDieback(model, calibration; use_amazon_gridcells=false, AMAZ_deforestation=false, ssp="SSP2", before=nothing, after=nothing)
    params = CSV.read("../data/AMAZparams.csv", DataFrame)
    if calibration ∉ params.Calibration
        throw(ArgumentError("Unknown AMAZ calibration"))
    end

    amazon = add_comp!(model, AmazonDieback, before=before, after=after)
    amazon[:b_AMAZ] = params[params.Calibration .== calibration, "b_AMAZ"][1]
    amazon[:max_CO2_AMAZ] = params[params.Calibration .== calibration, "CO2_AMAZ max (GtCO2)"][1]
    amazon[:Delta_AMAZ] = params[params.Calibration .== calibration, "Delta_AMAZ"][1]

    ssp_to_scenario = Dict("SSP2" => "245", "SSP3" => "370", "SSP5" => "585")
    if ssp ∉ keys(ssp_to_scenario)
        throw(ArgumentError("No Amazon gridcell data for SSP: $ssp. Available: SSP2, SSP3, SSP5"))
    end
    amazon[:AMAZ_scenario] = ssp_to_scenario[ssp]

    amazon[:probmult] = ones(dim_count(model, :time))
    amazon[:use_amazon_gridcells] = use_amazon_gridcells
    amazon[:AMAZ_deforestation] = AMAZ_deforestation

    amazon
end

##region my functions
function extract_tipping_years(scenario::String = "245", probmult = 1.0, deforestation::Bool = false)
    csv_path = deforestation ? "../data/amazon_risk_maps/AMAZ_grid_risk_deforestation.csv" : "../data/amazon_risk_maps/AMAZ_grid_risk_no_deforestation.csv"
    years = 2030:2099

    # Load full CSV once
    df = CSV.read(csv_path, DataFrame)
    n_gridcells = nrow(df)

    # Initialize tipping years array with 9999 (never tipped)
    tipping_years = fill(9999, n_gridcells)
    untipped = collect(1:n_gridcells)

    for year in years
        isempty(untipped) && break

        col_name = "risk_map_1deg_ssp$(scenario)_decade$(year)_mean"
        risk_data = df[!, col_name]

        for gridcell in untipped
            if risk_data[gridcell] * probmult >= 0.5
                tipping_years[gridcell] = year
            end
        end

        filter!(g -> tipping_years[g] == 9999, untipped)
    end

    return tipping_years
end

function extract_tipping_share(tipping_years, year::Int)
    tipping_cells_counter = 0
    
    for i in 1:length(tipping_years)
        if tipping_years[i] <= year && tipping_years[i] >= (year - 50)
            tipping_cells_counter +=1
        end
    end
    return tipping_cells_counter/length(tipping_years)
end

##endregion 
