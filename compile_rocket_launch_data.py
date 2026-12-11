from datetime import datetime
import numpy as np
import xarray as xr
import argparse
import pandas as pd
import requests
from tqdm import tqdm
import sys
from io import StringIO
from update_rocket_launch_data import update_mass_info
from collections import Counter

class import_launches:
    
    def __init__(self):
        """This function sets up the class."""
        self.session = requests.Session()

    def scrape_jsr(self,url,session):
        # Function to web scrape data and convert to a pandas DataFrame.
        response = session.get(url)
        if response.status_code == 200:
            
            filename = url.split("/")[-1]  # Use the last part of the URL as filename
            with open(f"gcat/{filename}", "w", encoding="utf-8") as f:
                f.write(response.text)
            
            # Convert the content to a file-like object for pandas
            tsv_data = StringIO(response.text)
            # Load the data into a pandas DataFrame
            df = pd.read_csv(tsv_data, delimiter="\t", dtype=object, low_memory=False)
        else:
            raise ImportError(f"Failed to fetch from JSR URL: {url}", response.status_code)
        return df

    def add_surface_altitude(self, demfile):
        """Sample ETOPO 2022 surface elevation (above mean sea level) at each launch site, in km."""
        lats = xr.DataArray([launch["Latitude"]  for launch in self.launches], dims="launches")
        lons = xr.DataArray([launch["Longitude"] for launch in self.launches], dims="launches")

        with xr.open_dataset(demfile) as dem:
            elev = dem["z"].sel(lat=lats, lon=lons, method="nearest").to_numpy()

        elev = np.clip(elev, 0, None) * 1e-3  # Make sure any negative values are clipped.
        for launch, z in zip(self.launches, elev):
            launch["Surface_Altitude"] = round(float(z),3)

    def get_launch_info(self):
        
        ####################################################################
        # Web scrape the launch data from Jonathan McDowell's JSR website.
        ####################################################################

        df       = self.scrape_jsr("https://planet4589.org/space/gcat/tsv/launch/launch.tsv",self.session)
        df_sites = self.scrape_jsr("https://planet4589.org/space/gcat/tsv/tables/sites.tsv",self.session)
        df_orgs  = self.scrape_jsr("https://planet4589.org/space/gcat/tsv/tables/orgs.tsv",self.session)
        df_lp    = self.scrape_jsr("https://planet4589.org/space/gcat/tsv/tables/lp.tsv", self.session)

        # Example dictionary mapping codes to orders
        code_to_order = {
            "ALP": 1, "BET": 2, "GAM": 3, "DEL": 4, "EPS": 5, "ZET": 6, "ETA": 7,
            "THE": 8, "IOT": 9, "KAP": 10, "LAM": 11, "MU": 12, "NU": 13, "XI": 14,
            "OMI": 15, "PI": 16, "RHO": 17, "SIG": 18, "TAU": 19, "UPS": 20,
            "PHI": 21, "CHI": 22, "PSI": 23, "OME": 24}
        
        def convert_launch_tag(tag):
            tag = tag.strip()
            if '-' in tag:
                return tag
            
            # Otherwise, assume format "YYYY (greek)"
            parts = tag.split()
            year = parts[0]
            mult = 0
            greek_letter = ""
            if len(parts) == 2:
                mult = 0
                greek_letter = parts[1]
            elif len(parts) == 3:
                greek_letter = parts[2]
                if parts[1] == "A":
                    mult = 1
                elif parts[1] == "B":
                    mult = 2
                else:
                    raise ValueError("Unexpected Launch Tag")

            number = code_to_order.get(greek_letter, 0) +mult*24
            return f"{year}-{str(number).zfill(3)}"          

        def convert_date(date):
            
            date = [s.replace("?", "") for s in date]
            yearstr = str(date[0])
            monstr  = str(datetime.strptime(date[1], '%b').month).zfill(2)
            try:
                daystr  = date[2].zfill(2)
            except:
                raise ValueError(f"Error converting date: {date}. Check the input format.")
            if len(date) >= 4:
                hrstr   = date[3][0:2].zfill(2)
                minstr  = date[3][2:4].zfill(2)
                secstr  = date[3][5:7].zfill(2) if ":" in date[3] else "00"
            else:
                hrstr   = "00"
                minstr  = "00"
                secstr  = "00"
            datestr = f"{yearstr}-{monstr}-{daystr}T{hrstr}:{minstr}:{secstr}Z"
            date_obj = pd.to_datetime(datestr, errors="coerce", utc=True)

            return date_obj
        
        df.drop(0, inplace=True)                                            # Remove the initial NaN row.
        df['#Launch_Tag'] = df['#Launch_Tag'].apply(convert_launch_tag)     # Convert the launch tag to a standard format.
        df = df[df["LaunchCode"].str.startswith(("O", "D", "N"), na=False)] # Include only orbital, near-orbital and deep space missions.
        df = df[~df["LaunchCode"].str[1].isin(["E", "A"])]                  # No pad explosions or pad aborts at the pad.
        df = df[~df["FailCode"].str.startswith("PE")]                       # No explosions near the pad.
        df = df[~df["#Launch_Tag"].str.contains("2021-U01", na=False)]      # Skip military launches.

        df["LaunchDate"] = [convert_date(str(x).split()) for x in df["Launch_Date"]]
        df = df[df["LaunchDate"] < pd.Timestamp("2026-01-01", tz="UTC")]    # Only include launches before 2026.
        df = df.reset_index()
        print("Found",len(df),"launches from GCAT.")

        ####################################################################
        # Extract the required launch activity data and convert to a dict.
        ####################################################################

        codes   = df_orgs["#Code"].str.strip() # List of the org codes.
        
        def org_lookup(col):
            return dict(zip(codes, df_orgs[col].fillna("?").str.strip()))
        
        # Dicts to make codes easier and quicker to look up
        name_of  = org_lookup("ShortName")
        state_of = org_lookup("StateCode")
        class_of = org_lookup("Class")
        ename_of = org_lookup("ShortEName")

        site_ucode = dict(zip(df_sites["#Site"].str.strip(), df_sites["UCode"].str.strip())) # Dict connecting site code to group code.
        df_lp["SiteGroup"] = [site_ucode.get(s.strip(), s.strip()) for s in df_lp["#Site"]]  # New column for the site group.

        ename_of = org_lookup("ShortEName")
        country_groups = dict.fromkeys(["SU", "RU"], "USSR/Russia") | dict.fromkeys(["F", "D", "I", "UK", "I-ESA", "I-ELDO"], "Europe")
        
        sector_names = {
            "A": "Academic, amateur and non-profit",
            "B": "Commercial",
            "C": "Government",
            "D": "Defense"
        }
        
        group_map = {
            "Kodiak Launch Complex, Kodiak Island, Alaska":                                   "Kodiak Launch Complex",
            "Pacific Spaceport Complex Alaska, Kodiak Island, Alaska":                        "Kodiak Launch Complex",
            "Spaceport Florida, Cape Canaveral":                                              "Cape Canaveral",
            "Space Florida, Cape Canaveral":                                                  "Cape Canaveral",
            "Cape Canaveral Air Station, Florida":                                            "Cape Canaveral",
            "Kagoshima Space Center, Kagoshima, Kyushu, Nippon":                              "Kagoshima Space Center (Uchinoura)",
            "Uchinoura Space Center, Kagoshima (formerly Kagoshima)":                         "Kagoshima Space Center (Uchinoura)",
            "South Base, Vandenberg Space Force Base, California":                            "Vandenberg Space Force Base",
            "Vandenberg Space Force Base, California":                                        "Vandenberg Space Force Base",
            "Vandenberg AFB, California":                                                     "Vandenberg Space Force Base",
            "South Vandenberg AFB, California":                                               "Vandenberg Space Force Base",
            "Naval Missile Facility, Point Arguello, California":                             "Vandenberg Space Force Base",
            "Mid-Atlantic Regional Spaceport, Wallops Island, Virginia":                      "Wallops Island",
            "Wallops Flight Facility, Wallops Island, Virginia":                              "Wallops Island",
            "Wallops Island Main Base, NASA Wallops Flight Facility, Chincoteague, Virginia": "Wallops Island",
            "NIIP-5, Baykonur, Kazakstan":                                                    "Baikonur Cosmodrome (Tyuratam)",
            "GIK-5, Baykonur, Kazakstan":                                                     "Baikonur Cosmodrome (Tyuratam)",
            "GTsP-4, Kapustin Yar, Volgograd, Rossiya":                                       "Kapustin Yar MSC",
            "GTsMP-4 MO RF, Znamensk (Kapustin Yar), Rossiya":                                "Kapustin Yar MSC",
            "Vostochniy, Svobodniy, Amurskaya Oblast', Rossiya":                              "Vostochny Cosmodrome",
            "GIK-2, Svobodniy, Amurskaya Oblast', Rossiya":                                   "Vostochny Cosmodrome",
            "GNIIP, Plesetsk, Rossiya":                                                       "Plesetsk Cosmodrome",
            "1-y Gosudarstvenniy Ispitatelniy Kosmodrom MO RF":                               "Plesetsk Cosmodrome",
            "GNIIP, VKS section, Plesetsk, Rossiya":                                          "Plesetsk Cosmodrome",
            "53-y Nauchno-Issledovatelskiy Ispitatelniy Poligon,":                            "Plesetsk Cosmodrome",
        }

        def process_launches(df):
            launches = []
            missing_pads = set()
            odd_sectors = set()
            for n, row in tqdm(df.iterrows(), total=len(df), desc="Processing rows"):
                
                df_site = df_sites[df_sites["#Site"] == row["Launch_Site"].replace("?", "")]
                site_row = df_site.iloc[0]
                
                normalized = group_map.get(df_site["Name"].values[0], df_site["Name"].values[0])
                
                # Use the group megaconstellation flag to classify megaconstellation launches.
                mcs_flag = False
                if " " in row["Group"]:
                    idx = row["Group"].index(" ")
                    char = row["Group"][idx + 1]
                    if char.lower() == "m":
                        mcs_flag = True

                if row["Variant"] == "?":
                    variant = "-"
                else:
                    variant = row["Variant"]

                agency_code = row["Agency"].split("/")[0].replace("?", "").strip()
                if agency_code not in name_of:
                    print(f"Warning: no organisation for code {row['Agency']}.")
                org_name = name_of.get(agency_code, row["Agency"].strip())
                cls      = class_of.get(agency_code, "?")
                sector   = sector_names.get(cls, cls)
                state    = state_of.get(agency_code, "?")
                country = country_groups.get(state, ename_of.get(state, state))
                if cls not in ("B", "C", "D"):
                    odd_sectors.add((sector, agency_code, org_name))
                entity = org_name if cls == "B" else sector

                def pad_coords(site, pad):

                    # Look up the group name. This is to account for renaming of older sites like NIIP-5.
                    group  = site_ucode.get(site, site)
                    lp_row = df_lp[(df_lp["SiteGroup"] == group) & (df_lp["Code"].str.strip()  == pad)]

                    if len(lp_row) != 1:
                        return None
                    lat_str = lp_row.iloc[0]["Latitude"].replace("?", "").strip()
                    lon_str = lp_row.iloc[0]["Longitude"].replace("?", "").strip()
                    if lat_str in ["", "-"] or lon_str in ["", "-"]:
                        return None
                    return float(lat_str), float(lon_str)

                launch_site = str(row["Launch_Site"]).replace("?", "").strip()
                launch_pad  = str(row["Launch_Pad"]).replace("?", "").strip()
                if launch_pad == "lC9A":
                    launch_pad = "LC9A"  # Typo in GCAT
                ascent_site = str(row["Ascent_Site"]).replace("?", "").strip()

                if ascent_site != "-":
                    ascent_pad  = str(row["Ascent_Pad"]).replace("?", "").strip()
                    coords = pad_coords(ascent_site, ascent_pad)
                    if coords is None:
                        raise ValueError(f"No unique launch pad for ascent site {ascent_site} and ascent pad {ascent_pad}.")
                else:
                    coords = pad_coords(launch_site, launch_pad)
                    if coords is None and launch_site == "TYSC":
                        coords = (38.85, 111.61)
                    if coords is None:
                        if launch_pad != "-":
                            missing_pads.add((launch_site, launch_pad))
                        coords = (float(site_row["Latitude"].strip()), float(site_row["Longitude"].strip()))

                lat, lon = coords

                launches.append({
                    "COSPAR_ID":              row["#Launch_Tag"].strip(),
                    "Date":                   convert_date(row["Launch_Date"].split()),
                    "Site":                   normalized,
                    "Latitude":               lat,
                    "Longitude":              lon,
                    "Rocket_Name":            row["LV_Type"],
                    "Rocket_Variant":         variant.replace("?",""),
                    "Megaconstellation_Flag": mcs_flag,
                    "Country":                country,
                    "Entity":                 entity,
                    "Fail_Code":              str(row["FailCode"]).strip(),
                })

            for site, pad in sorted(missing_pads):
                print(f"No pad match: {site} {pad}")
                
            for sector, code, org in sorted(odd_sectors):
                print(f"Non-standard sector: {sector} ({code} - {org})")

            return launches

        self.launches = process_launches(df) 
        self.add_surface_altitude("./databases/ETOPO_2022_v1_60s_N90W180_surface.nc")

        # This is a hilly coastal location, and so the alitude lookup wrongly sets the height to sea level.
        for launch in self.launches:
            if launch["Site"] == "Kagoshima Space Center (Uchinoura)" and launch["Surface_Altitude"] == 0:
                launch["Surface_Altitude"] = 0.1
   
    def launch_info_to_netcdf(self):
        """This saves the launch information as a NetCDF file for later processing for GEOS-Chem.
        """        
        
        if not self.launches:
            print("No launch data to save.")
            return

        dims = 'launches'

        def get_field(field):
            values = [launch[field] for launch in self.launches]

            if field == "Date":
                values = np.array([v.tz_convert(None) for v in values], dtype="datetime64[ns]")
            
            elif field in ["COSPAR_ID","Site","Rocket_Name","Rocket_Variant","Country","Entity","Fail_Code"]:
                values = np.array(values, dtype=str)

            return values

        fields = ["COSPAR_ID","Date","Longitude","Latitude","Surface_Altitude","Site","Rocket_Name","Rocket_Variant","Megaconstellation_Flag","Country","Entity","Fail_Code"]

        # Create DataArrays dynamically
        data_arrays = {}
        for field in fields:
            var_name = field.replace("_", " ").title()
            attrs = dict(long_name=var_name, short_name=var_name)
            data_arrays[field] = xr.DataArray(get_field(field), dims=dims, attrs=attrs)
        
        ds = xr.Dataset(data_arrays)

        # Add units only to specific variables
        ds['Longitude'].attrs['units'] = "Degrees"
        ds['Latitude'].attrs['units']  = "Degrees"
        ds['Surface_Altitude'].attrs['units'] = "km"
             
        #Save to file and close the dataset     
        ds.to_netcdf("./databases/launch_activity_data.nc")
        df_out = ds.to_dataframe().sort_values("COSPAR_ID")
        df_out.to_csv("./databases/launch_activity_data.csv", index=False)
        ds.close()

    def get_rocket_info(self):
        
        self.unique_rocket_list = []
        with xr.open_dataset(f'./databases/launch_activity_data.nc', decode_times=False) as ds:
            vehicle_names = ds['Rocket_Name'].values
            vehicle_variants = ds['Rocket_Variant'].values

        vehicles_combined = np.array(list(zip(vehicle_names, vehicle_variants)))
        unique_vehicle_names = np.unique(vehicles_combined, axis=0)

        # Load in the stage event altitude data from the file.
        stage_alt_dict = {}
        df_alts = pd.read_csv("./input_files/launch_event_altitudes.csv", dtype={"Rocket": str, "Variant": str})
        for _, r in df_alts.iterrows():
            for stage in ["BECO", "MECO", "SEI1", "SECO"]:
                val = pd.to_numeric(r[stage], errors="coerce")
                stage_alt_dict[f"{r['Rocket']} {r['Variant']} {stage}"] = np.float64(val)

        config_map = {
            # booster, s1, s2, s3, s4, s5
            (True,  True,  False, False, False, False): 0,
            (True,  True,  True,  False, False, False): 0,
            (True,  True,  True,  True,  False, False): 1,
            (True,  True,  True,  True,  True , False): 2,
            (True,  True,  True,  True,  True , True):  2,
            (False, True,  True,  False, False, False): 3,
            (False, True,  True,  True,  False, False): 4,
            (False, True,  True,  True,  True , False): 5,
            (False, True,  True,  True,  True , True):  5
        }

        df_vehicles, df_stages, df_engines = pd.DataFrame(), pd.DataFrame(), pd.DataFrame()
        _ = self.scrape_jsr("https://planet4589.org/space/gcat/tsv/tables/lv.tsv",self.session) 
        df_vehicles = self.scrape_jsr("https://planet4589.org/space/gcat/tsv/tables/lvs.tsv",self.session) 
        df_stages   = self.scrape_jsr("https://planet4589.org/space/gcat/tsv/tables/stages.tsv",self.session)
        df_engines  = self.scrape_jsr("https://planet4589.org/space/gcat/tsv/tables/engines.tsv",self.session)
        self.stage_records = []
        prop_stages, prop_launches = Counter(), Counter()
        launch_counts = Counter(zip(vehicle_names, vehicle_variants))
        #Loop over all rockets, and pull the information for each.
        for i, (name, variant) in enumerate(unique_vehicle_names):

            #Set up the arrays to hold the rocket info.
            temp_dict = {
                "proxy":          "",
                "Booster Number": 0,
                "Fairing Mass":   0,
                "name":           name,
                "variant":        variant,
            }

            for j in range(-1,6):
                temp_dict.update({
                    f"Stage{j} Fuel Type":       "",
                    f"Stage{j} Propellant Mass": 0,
                    f"Stage{j} Stage Mass":      0,
                    f"Stage{j} Propellant Uncertainty": 0,
                })
            ratio_stages, stage_names = {}, {}
            rocket_oxidisers = set()
            # First find the vehicle and its stages in the vehicles databases.
            df_vehicle = df_vehicles[(df_vehicles["#LV_Name"] == name) & (df_vehicles["LV_Variant"] == variant)].reset_index()

            # Then loop over all stages to extract mass information. 
            for i, row in df_vehicle.iterrows():

                # Get the stage number.
                stage_number = row['Stage_No'].strip()
                if stage_number == "A":
                    print(f"{name} is air-launched.")
                if stage_number in ["F","P","C","A"]: # Skip fairings, payloads, components (interstages), air launches. 
                    continue
                else:
                    stage_number = int(stage_number)

                # Skip Post-Boost Propulsion System (Start rocket, uses N2).
                if row["Stage_Name"] in ["DS"]:
                    continue
                
                # Find the stage in the stages database.
                df_stage = df_stages[df_stages["#Stage_Name"] == row["Stage_Name"]]
                if len(df_stage) != 1:
                    raise ValueError(f"Warning: Found {len(df_stage)} stages for stage {row['Stage_Name']} of {name}.")

                if stage_number > 5: 
                    raise ValueError("Too many stages for",name,variant,stage_number,"-",row["Stage_Name"])
                elif stage_number < 0:
                    print("Negative stage number for",name,variant,stage_number,"-",row["Stage_Name"])

                # Get the dry mass and wet mass and handle.
                dry_mass    = df_stage["Dry_Mass"].values[0].replace("?","").strip()
                launch_mass = df_stage["Launch_Mass"].values[0].replace("?","").strip()
                lm_un, dm_un = 0.0, 0.0
                dry_mass    = None if dry_mass    == '-' or pd.isna(dry_mass)    else float(dry_mass)
                launch_mass = None if launch_mass == '-' or pd.isna(launch_mass) else float(launch_mass)*1000
                if stage_number > 0 and int(row["Multiplicity"]) != 1 and name not in ["Conestoga 1620", "NOTS EV1"]:
                    # NOTS EV1 is air-launched, and just has multiple engines on first and second stages.
                    # Conestoga 1620 is modular so has multiples for 1st and 2nd stages.
                    print(f'Potential booster found for {name} {variant} - stage {stage_number} x {int(row["Multiplicity"])}')
                if stage_number == 0:
                    temp_dict["Booster Number"] = int(row["Multiplicity"])
                if dry_mass != None:
                    dry_mass    = dry_mass * int(row["Multiplicity"])
                    dm_un = 0.2 * dry_mass if df_stage["Dry_Mass_Flag"].item().strip() == "?" else 0.04 * dry_mass
                if launch_mass != None:
                    launch_mass = launch_mass * int(row["Multiplicity"])   
                    lm_un = 0.2 * launch_mass if df_stage["Launch_Mass_Flag"].item().strip() == "?" else 0.04 * launch_mass
                
                # Going to use a constant mass ratio when we have the launch mass but not the dry.
                # Jonathan McDowell said this is a reasonable estimate.
                if launch_mass is not None and dry_mass is None:
                    dry_mass = launch_mass / 10
                    ratio_stages[stage_number] = dry_mass
                    dm_un = 0
                    # Scale the launch mass uncertainty to the propellant mass, and take into account error in the ratio.
                    lm_un = np.sqrt((lm_un * 0.9)**2 + (0.07 * 0.9 * launch_mass)**2)
                elif row["Stage_Name"] in ["Atlas Booster","Atlas B Booster","Atlas D Booster","Atlas E/F Booster"]:
                    # Atlas boosters were fed propellant from the main stage, so they essentially have zero propellant mass (dry mass = launch mass in GCAT).
                    # We shall include them as a stage with zero propellant mass, as we need the dry mass for the re-entry emissions.
                    lm_un, dm_un = 0.0, 0.0
                    pass
                elif dry_mass is not None and row["Stage_Name"] in ["NOTS 8in","NOTS 3in Sph."]:
                    # These have a zero launch mass.
                    launch_mass = dry_mass * 10 
                    lm_un = dm_un * 9 # Same as for the opposite ratio case. Scale dry mass uncertainty to propellant. 
                    dm_un = 0
                elif launch_mass == dry_mass and not (launch_mass is None or launch_mass == 0):
                    print(f'Warning: Launch Mass is equal to Dry Mass for {row["Stage_Name"]} - {launch_mass}')
                
                # These are fixed later in update_mass_info, so suppress warnings here.
                if (name not in ["Angara-1.2","Chang Zheng 2C/YZ-1S","Chang Zheng 12","Chang Zheng 12A","Strela","Nuri","Juno II","Jupiter C"] 
                    and row["Stage_Name"] not in [
                        "YZ-1",   # Using DW.
                        "YZ-1A",  # Using DW.
                        "YZ-1S",  # Using DW.
                        "YZ-2",   # Using DW.
                        "YZ-3",   # DW dry and wet are equal, so basing off YZ-1S
                        "CZ-K2-3" # Using NB.
                        ]): 
                    
                    if not dry_mass:
                        print(f"Missing dry mass for Rocket:    {name,variant}, Stage: {stage_number} - {row['Stage_Name']}")
                    if not launch_mass:
                        print(f"Missing launch mass for Rocket: {name,variant}, Stage: {stage_number} - {row['Stage_Name']}")

                temp_dict[f"Stage{stage_number} Stage Mass"] = dry_mass
                if dry_mass is not None and launch_mass is not None:
                    temp_dict[f"Stage{stage_number} Propellant Mass"] = launch_mass - dry_mass
                    temp_dict[f"Stage{stage_number} Propellant Uncertainty"] = np.sqrt(lm_un**2 + dm_un**2)

                stage_names[stage_number] = (row["Stage_Name"], int(row["Multiplicity"]))

                # Get the propellant info from the engine database.
                df_engine = df_engines[df_engines["#Name"] == df_stage["Engine"].values[0]]
                if len(df_engine) == 1:
                    
                    prop_name = df_engine["Group"].values[0]
                    prop_stages[prop_name] += 1
                    rocket_oxidisers.add(prop_name)
                    
                    # Assign the propellant type.
                    if (prop_name == "Solid") or (df_engine["Fuel"].values[0].strip() == "Polyethylene") or (df_engine["Fuel"].values[0].strip() == "Paraffin"):
                        # Assuming that hybrid H2O2/Polyethylene or Lox/Paraffin engines are close enough to solid fuel.
                        fuel_type = "Solid"
                    elif prop_name == "LOX/Methane":
                        fuel_type = "Methane"
                    elif prop_name == "LOX/LH2":
                        fuel_type = "Hydrogen"
                    elif ("Kero" in prop_name) or (prop_name in ["NA/Turps","LOX/Propane"]): 
                        # Assuming that nitric acid + turpentine is similar to kerosene.
                        fuel_type = "Kerosene"
                    elif prop_name in ["NTO/UDMH","MonoHyd","NA/UDMH","LOX/UDMH","NTO/Hyd","Green"]:
                        fuel_type = "Hypergolic"
                    else:
                        print("Missing fuel type", prop_name,name,variant,stage_number) 
                        fuel_type = None
                elif name in ["Yinli-1","Jielong-3","Lijian-1"]:
                    # These catch when the engine is not in the database but the propellant type is known from other sources.
                    # Its the ZK-1A and YL-1 engines.
                    fuel_type = "Solid"
                else:
                    print(f"Warning: Found {len(df_engine)} engines for stage {row['Stage_Name']} of {name,variant}.")
                    fuel_type = None

                temp_dict[f"Stage{stage_number} Fuel Type"] = fuel_type
            
            for ox in rocket_oxidisers:
                prop_launches[ox] += launch_counts[(name, variant)]

            # Handle any incomplete/incorrect propellant/stage mass information.
            temp_dict = update_mass_info(temp_dict, temp_dict["name"], variant)
            
            for stage_number, (stage_name, mult) in stage_names.items():
                dry  = temp_dict[f"Stage{stage_number} Stage Mass"]
                prop = temp_dict[f"Stage{stage_number} Propellant Mass"]
                if not dry:
                    continue
                used_ratio = stage_number in ratio_stages and dry == ratio_stages[stage_number]
                self.stage_records.append({
                    "Stage_Name": stage_name, "Stage_No": stage_number,
                    "Launch_Mass": (prop + dry) / mult, "Dry_Mass": dry / mult,
                    "Ratio_Used": used_ratio,
                })

            # Find the event altitude information and look up configuration
            stage_alts = {key: stage_alt_dict.get(f"{name} {variant} {key}", np.nan) for key in ['BECO', 'MECO', 'SEI1', 'SECO']}

            stages = tuple(bool(temp_dict[f"Stage{i} Fuel Type"]) for i in range(6))
            rocket_config_type = config_map.get(stages) #type: ignore

            if rocket_config_type is None:
                raise IndexError(f"Incorrect rocket configuration for {name,variant} (stages={stages})")
            
            temp_dict["BECO"] = stage_alts['BECO']
            temp_dict["MECO"] = stage_alts['MECO']
            temp_dict["SEI1"] = stage_alts['SEI1']
            temp_dict["SECO"] = stage_alts['SECO']
            temp_dict["Rocket_Config"] = rocket_config_type

            # Update the rocket list.   
            self.unique_rocket_list.append(temp_dict) 

        df_ratio = pd.DataFrame(self.stage_records).drop_duplicates("Stage_Name")
        df_ratio.to_csv("./databases/stage_mass_ratios.csv", index=False)
        print(f"Used launch/dry mass ratio for {df_ratio['Ratio_Used'].sum()}/{len(df_ratio)} unique stages.")
        
        # Print the oxidisers used for kerosene.
        print(f"{'Oxidiser':<12} {'Stages':>6} {'Launches':>8}")
        for ox, n_stages in prop_stages.most_common():
            print(f"{ox:<12} {n_stages:>6} {prop_launches[ox]:>8}")
        print(f"{'Total':<12} {sum(prop_stages.values()):>6} {sum(prop_launches.values()):>8}")
        
    def rocket_info_to_netcdf(self):
        """
        This saves the propellant information as a NetCDF file for later processing for GEOS-Chem.
        Recommended to ignore if you don't need this.
        """        
        #Set up the dimensions of the netcdf file.
        dims = 'rockets'

        def safe_mass(val):
            return float(val or 0.0)
        
        fields = {
            "Rocket_Name":    ("name", None),
            "Rocket_Variant": ("variant", None),
            "Booster_No":     ("Booster Number", None),
            "Fairing_Mass":   ("Fairing Mass", "kg"),
            "Proxy_Rocket":   ("proxy", None),
            "BECO":           ("BECO", None),
            "MECO":           ("MECO", None),
            "SEI1":           ("SEI1", None),
            "SECO":           ("SECO", None),
            "Rocket_Config":  ("Rocket_Config", None),
        }

        # Add stages dynamically
        for stage in range(-1, 6):  # Stage-1 to Stage5
            fields.update({
                f"Stage{stage}_PropMass":  (f"Stage{stage} Propellant Mass", "kg"),
                f"Stage{stage}_Fuel_Type": (f"Stage{stage} Fuel Type", None),
                f"Stage{stage}_StageMass": (f"Stage{stage} Stage Mass", "kg"),
                f"Stage{stage}_PropUncer": (f"Stage{stage} Propellant Uncertainty", "kg"),
            })

        # Build data arrays in one pass
        data_vars = {}
        for field_name, (rocket_key, units) in fields.items():
            values = []
            for rocket in self.unique_rocket_list:
                val = rocket[rocket_key]
                if "Stage Mass" in rocket_key:
                    val = safe_mass(val)
                values.append(val)

            attrs = {"long_name": rocket_key}
            if units:
                attrs["units"] = units

            data_vars[field_name] = xr.DataArray(values, dims=dims, attrs=attrs)        
        
        # Create an xarray Dataset from the DataArrays.
        ds = xr.Dataset(data_vars)
        
        #Save to file and close the DataSet     
        ds.to_netcdf(f'./databases/rocket_attributes.nc')
        ds.to_dataframe().sort_values(["Rocket_Name", "Rocket_Variant"]).to_csv("./databases/rocket_attributes.csv", index=False)
        ds.close()
                         
if __name__ == "__main__":
    """The main running of the program goes here. 
    All of the functions are inside the import_launches class.
    Call each of the functions using import_launches._function_
    e.g. import_launches.launches_per_year(start_year,end_year)
    """         

    current_year = (datetime.now().year)
    
    # Set up the arguments for each function.
    parser = argparse.ArgumentParser()
    parser.add_argument('-li',   "--launch_info",              action='store_true',                                 help='Get launch info.')
    parser.add_argument('-sli',  "--save_launch_info",         action='store_true',                                 help='Save launch info.')
    parser.add_argument('-ri',   "--rocket_info",              action='store_true',                                 help='Get rocket info.')
    parser.add_argument('-sri',  "--save_rocket_info",         action='store_true',                                 help='Save launch info.')
    args = parser.parse_args()
    
    print(f"Processing from 1957 to {current_year}.")  
    
    #Loop over all years and run functions depending on input arguments.
    LaunchData = import_launches()   

    if args.launch_info == True:
        LaunchData.get_launch_info()
        if args.save_launch_info == True:
            LaunchData.launch_info_to_netcdf()  

    if args.rocket_info == True:
        LaunchData.get_rocket_info()      
        if args.save_rocket_info == True:
            LaunchData.rocket_info_to_netcdf()
