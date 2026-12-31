@defcomp AmazonDieback begin
    gridcell = Index()

    # Variables
    p_AMAZ = Variable(index=[time])
    I_AMAZ = Variable{Bool}(index=[time])
    CO2_AMAZ = Variable(index=[time], unit="GtCO2")
    cum_CO2_AMAZ = Variable(index=[time], unit="GtCO2")
    tipping_share = Variable(index=[time])
    tipping_year = Variable(index=[gridcell], unit="year")


    # Parameters
    T_AT = Parameter(index=[time], unit="degC")
    probmult = Parameter(index=[time])
    #Updated Parameters
    use_amazon_gridcells = Parameter{Bool}()
    hazard = Parameter(index=[time, gridcell])        
    uniforms_grid = Parameter(index=[time, gridcell]) 
    uniform_AMAZ = Parameter()                        

    uniforms = Parameter(index=[time])
    b_AMAZ = Parameter(unit="1/degC")
    max_CO2_AMAZ = Parameter(unit="GtCO2")
    Delta_AMAZ = Parameter(unit="year")

    function run_timestep(pp, vv, dd, tt)
        if pp.use_amazon_gridcells
            if is_first(tt)
                for gg in dd.gridcell
                    vv.tipping_year[gg] = Inf # every run starts with no gridcell tipped
                end
            end

            for gg in dd.gridcell
                # only gridcells that have not tipped yet can tip, so t_i stays fixed
                if vv.tipping_year[gg] == Inf && pp.uniforms_grid[tt, gg] < min(pp.hazard[tt, gg] * pp.probmult[tt], 1)
                    vv.tipping_year[gg] = gettime(tt)
                end
            end

            # S_tip(t): share of gridcells that are releasing carbon this year
            vv.tipping_share[tt] = extract_tipping_share(vv.tipping_year, gettime(tt), pp.Delta_AMAZ)
        end
        
        ## Determine if Amazon dieback is triggered
        if is_first(tt) #if its the first one
            if pp.use_amazon_gridcells #if we are using the gridcell data
                vv.CO2_AMAZ[tt] = vv.tipping_share[tt] * pp.max_CO2_AMAZ / pp.Delta_AMAZ
                vv.cum_CO2_AMAZ[tt] = vv.CO2_AMAZ[tt]
                vv.p_AMAZ[tt] = vv.cum_CO2_AMAZ[tt] / pp.max_CO2_AMAZ
                vv.I_AMAZ[tt] = pp.uniform_AMAZ < vv.p_AMAZ[tt]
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
                vv.CO2_AMAZ[tt] = vv.tipping_share[tt] * pp.max_CO2_AMAZ / pp.Delta_AMAZ
                vv.cum_CO2_AMAZ[tt] = vv.cum_CO2_AMAZ[tt-1] + vv.CO2_AMAZ[tt]
                vv.p_AMAZ[tt] = vv.cum_CO2_AMAZ[tt] / pp.max_CO2_AMAZ
                vv.I_AMAZ[tt] = vv.I_AMAZ[tt-1] || (pp.uniform_AMAZ < vv.p_AMAZ[tt])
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
    if use_amazon_gridcells && ssp ∉ keys(ssp_to_scenario)
        throw(ArgumentError("No Amazon gridcell data for SSP: $ssp. Available: SSP2, SSP3, SSP5"))
    end

    amazon[:probmult] = ones(dim_count(model, :time))
    amazon[:use_amazon_gridcells] = use_amazon_gridcells

    n_time = dim_count(model, :time)
    n_gridcells = dim_count(model, :gridcell)
    if use_amazon_gridcells
        amazon[:hazard] = compute_hazard(ssp_to_scenario[ssp], AMAZ_deforestation, dim_keys(model, :time))
    else
        amazon[:hazard] = zeros(n_time, n_gridcells) # not used by the default META Amazon
    end
    amazon[:uniforms_grid] = rand(n_time, n_gridcells)
    amazon[:uniform_AMAZ] = rand()


    amazon
end

function compute_hazard(scenario::String, deforestation::Bool, model_years)
    csv_path = deforestation ? "../data/amazon_risk_maps/AMAZ_grid_risk_deforestation.csv" : "../data/amazon_risk_maps/AMAZ_grid_risk_no_deforestation.csv"
    df = CSV.read(csv_path, DataFrame)

    hazard = zeros(length(model_years), nrow(df))
    P_before = zeros(nrow(df)) # P_i(t-1), starts with P_i(2029) = 0

    for year in 2030:2099
        p_tip = df[!, "risk_map_1deg_ssp$(scenario)_decade$(year)_mean"]
        P = max.(P_before, p_tip) # running maximum

        tt = findfirst(==(year), model_years)
        for gridcell in 1:nrow(df)
            if P_before[gridcell] == 1
                hazard[tt, gridcell] = 1.0
            else
                hazard[tt, gridcell] = (P[gridcell] - P_before[gridcell]) / (1 - P_before[gridcell])
            end
        end

        P_before = P
    end

    return hazard
end
function extract_tipping_share(tipping_years, year::Int, Delta)
    tipping_cells_counter = 0
    
    for i in 1:length(tipping_years)
        if tipping_years[i] <= year && tipping_years[i] > (year - Delta)
            tipping_cells_counter +=1
        end
    end
    return tipping_cells_counter/length(tipping_years)
end

