import openmc
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import openmc.deplete

# ---------------- depletion inputs ----------------
CHAIN_FILE = "endfb80/chain_endfb81_fast.xml"   # fast-spectrum chain; set your path
POWER_MWTH = 20.0                    # PLACEHOLDER: set your thermal power
TIME_STEPS = [0.1, 0.2, 0.4, 0.8, 1.6, 2.5, 5, 10, 20, 40, 80, 100, 200, 400, 800]

#get cross-section data

openmc.config['cross_sections'] = "endfb80/endfb-viii.1-hdf5/cross_sections.xml"

PIN_PITCH = 1.4

ASSEMBLY_PITCH = 17 * PIN_PITCH               
ASSEMBLY_EDGE = ASSEMBLY_PITCH / np.sqrt(3)   
SCALE = ASSEMBLY_PITCH / 21.08                

#defining materials

#outer rings of fuel with fissionable material. some amount of pu240 to breed pu241.
#will evaluate later on whether a greater fertile load is needed

fuel_fert = openmc.Material(name='U-Pu-Zr')
fuel_fert.add_nuclide('Pu238', 0.02, 'wo')
fuel_fert.add_nuclide('Pu239', 0.06, 'wo')
fuel_fert.add_nuclide('Pu240', 0.03, 'wo')
fuel_fert.add_nuclide('Pu241', 0.04, 'wo')
fuel_fert.add_element('Zr', 0.10, 'wo')
fuel_fert.add_element('U', 0.75, 'wo')
fuel_fert.set_density('g/cm3', 16.0)

#basic uzr for inner fuel rings

fuel_fiss = openmc.Material(name="U-Zr")
fuel_fiss.add_element('U', 0.9, 'wo')
fuel_fiss.add_element('Zr', 0.1, 'wo')
fuel_fiss.set_density('g/cm3', 16.0)


coolant = openmc.Material(name='Sodium Coolant')
coolant.add_element('Na', 1.0)
coolant.set_density('g/cm3', 0.96)

clad = openmc.Material(name='SS316 Cladding')
clad.set_density('g/cm3', 7.98)
clad.add_element('Fe', 0.655, 'wo')
clad.add_element('Cr', 0.170, 'wo')
clad.add_element('Ni', 0.120, 'wo')
clad.add_element('Mo', 0.025, 'wo')
clad.add_element('Mn', 0.020, 'wo')
clad.add_element('Si', 0.010, 'wo')

#outermost rings of core are reflective material: lead

reflect = openmc.Material(name="Lead Reflector")
reflect.add_element('Pb', 1.0)
reflect.set_density('g/cm3', 11.34)

ctrl_rod = openmc.Material(name="B4C Control Rod")
ctrl_rod.add_nuclide('B10', 3.0, 'ao')
ctrl_rod.add_nuclide('B11', 1.0, 'ao')
ctrl_rod.add_element('C', 1.0, 'ao')
ctrl_rod.set_density('g/cm3', 2.52)


#export materials
materials_file = openmc.Materials([fuel_fiss, fuel_fert, coolant, clad, reflect, ctrl_rod])
materials_file.export_to_xml()

#begin defining geometries

#fuel element radii
fuel_or = openmc.ZCylinder(surface_id=1, r=0.943/2) 
clad_ir = openmc.ZCylinder(surface_id=2, r=0.973/2) 
clad_or = openmc.ZCylinder(surface_id=3, r=1.073/2) 

assert PIN_PITCH >= 2 * clad_or.r, "PIN_PITCH is smaller than the pin diameter"

#total reactor length of 4.9m
top = openmc.ZPlane(surface_id=4, z0=+100, boundary_type='vacuum')
bottom = openmc.ZPlane(surface_id=5, z0=-100, boundary_type='vacuum') 

fuel_region = -fuel_or & -top & +bottom
gap_region  = +fuel_or & -clad_ir  & -top & +bottom
clad_region = +clad_ir & -clad_or  & -top & +bottom
#the sodum isn't technically used as a moderator, but the naming convention is convenient
moderator_region = +clad_or & -top & +bottom
 
def make_pin(fuel, universe_id, first_cell_id):
    c_fuel = openmc.Cell(cell_id=first_cell_id,     fill=fuel,    region=fuel_region)
    c_gap  = openmc.Cell(cell_id=first_cell_id + 1, fill=coolant, region=gap_region)
    c_clad = openmc.Cell(cell_id=first_cell_id + 2, fill=clad,    region=clad_region)
    c_na   = openmc.Cell(cell_id=first_cell_id + 3, fill=coolant, region=moderator_region)
    return openmc.Universe(universe_id=universe_id, cells=[c_fuel, c_gap, c_clad, c_na])

fiss_u = make_pin(fuel_fiss, 1, 31)
fert_u = make_pin(fuel_fert, 2, 35)

#fills space between fuel elements (or anything undefined) with sodium coolant
sodium_mod_cell = openmc.Cell(cell_id=6, fill=coolant)
sodium_mod_u = openmc.Universe(universe_id=3, cells=(sodium_mod_cell,))

#create a lattice for assemblies with 
fiss_lat = openmc.HexLattice(lattice_id=101, name='fissionable assembly')
fiss_lat.center = (0., 0.)
fiss_lat.pitch = (PIN_PITCH,)
fiss_lat.orientation = 'x'
fiss_lat.outer = sodium_mod_u

# Create rings of fuel universes that will fill the lattice
fiss_one = [fiss_u]*1
fiss_two = [fiss_u]*6
fiss_three = [fiss_u]*12
fiss_four = [fiss_u]*18
fiss_five = [fiss_u]*24
fiss_six = [fiss_u]*30
fiss_seven = [fiss_u]*36
fiss_eight = [fiss_u]*42
fiss_nine = [fiss_u]*48

fiss_lat.universes = [fiss_nine,fiss_eight,fiss_seven,fiss_six,fiss_five,fiss_four,fiss_three,fiss_two,fiss_one]

# Create the prism that will contain the lattice
out_fiss_surface = -openmc.model.HexagonalPrism(edge_length=ASSEMBLY_EDGE, orientation='x')

# Fill a cell with the lattice. This cell is filled with the lattice and contained within the prism.
fiss_assembly = openmc.Cell(cell_id=7, fill=fiss_lat, region=out_fiss_surface & -top & +bottom)

# Fill a cell with a material that will surround the lattice
out_fiss_assembly  = openmc.Cell(cell_id=8, fill=coolant, region=~out_fiss_surface & -top & +bottom)

# Create a universe that contains both 
main_fiss_u = openmc.Universe(universe_id=4, cells=[fiss_assembly, out_fiss_assembly])

# Define a lattice for outer assemblies
fert_lat = openmc.HexLattice(lattice_id=102, name='fertile assembly')
fert_lat.center = (0., 0.)
fert_lat.pitch = (PIN_PITCH,)
fert_lat.orientation = 'x'
fert_lat.outer = sodium_mod_u

# Create rings of fuel universes that will fill the lattice
fert_one = [fert_u]*1
fert_two = [fert_u]*6
fert_three = [fert_u]*12
fert_four = [fert_u]*18
fert_five = [fert_u]*24
fert_six = [fert_u]*30
fert_seven = [fert_u]*36
fert_eight = [fert_u]*42
fert_nine = [fert_u]*48

fert_lat.universes = [fert_nine,fert_eight,fert_seven,fert_six,fert_five,fert_four,fert_three,fert_two,fert_one]

# prism for containing the lattice/assembly
outer_fert_surface = -openmc.model.HexagonalPrism(edge_length=ASSEMBLY_EDGE)

#fill a cell with lattice = assembly
fert_assembly = openmc.Cell(cell_id=9, fill=fert_lat, region=outer_fert_surface & -top & +bottom)

#fill outside prism with sodium coolant
out_fert_assembly  = openmc.Cell(cell_id=10, fill=coolant,  region=~outer_fert_surface & -top & +bottom)

#universe creation for fertile assembly
main_fert_u = openmc.Universe(universe_id=5, cells=[fert_assembly, out_fert_assembly])


#control rod lattice

rod_tip_z = 0.0
rod_tip = openmc.ZPlane(z0=rod_tip_z)

abs_or      = openmc.ZCylinder(r=8.0)   # B4C radius
rod_gap_or  = openmc.ZCylinder(r=8.1)   # sodium gap
rod_clad_or = openmc.ZCylinder(r=8.6)   # steel tube outer radius (0.5 cm wall)

ctrl_abs   = openmc.Cell(cell_id=11, fill=ctrl_rod, region=-abs_or & -top & +rod_tip)
ctrl_below = openmc.Cell(cell_id=12, fill=coolant,  region=-abs_or & -rod_tip & +bottom)   # sodium where rod is withdrawn
ctrl_gap   = openmc.Cell(cell_id=13, fill=coolant,  region=+abs_or & -rod_gap_or & -top & +bottom)
ctrl_clad  = openmc.Cell(cell_id=14, fill=clad,     region=+rod_gap_or & -rod_clad_or & -top & +bottom)
ctrl_na    = openmc.Cell(cell_id=15, fill=coolant,  region=+rod_clad_or & -top & +bottom)
# no prism needed: the core lattice cell clips this universe, and sodium fills everything outside the tube
ctrl_u     = openmc.Universe(universe_id=8, cells=[ctrl_abs, ctrl_below, ctrl_gap, ctrl_clad, ctrl_na])

#create reflector region. just a block of sorts

ref_cell = openmc.Cell(cell_id=18, fill=reflect)
ref_u = openmc.Universe(universe_id=9, cells=[ref_cell])


#defining core lattice. assemblies go in here
core_lat = openmc.HexLattice(lattice_id=104, name='core')
core_lat.center = (0., 0.)
core_lat.pitch = (ASSEMBLY_PITCH,)
core_lat.outer = sodium_mod_u

#rings of assemblies for filling core

ring_six = [ref_u] * 30
ring_five = [main_fert_u] * 24
#ring_four = ([main_fert_u] + [ctrl_u])*9
ring_four = [main_fert_u]*18
ring_three = [main_fiss_u]*12
ring_two = [main_fiss_u]*6
ring_one = [main_fiss_u]*1

outer_core_surface = -openmc.model.HexagonalPrism(edge_length=120.0 * SCALE, boundary_type='vacuum')


core = openmc.Cell(cell_id=20, fill=core_lat, region=outer_core_surface & -top & +bottom) 
main_u = openmc.Universe(universe_id=10, cells=[core]) 




core_lat.universes = [ring_six,
                      ring_five, ring_four,ring_three, ring_two, ring_one]

geom = openmc.Geometry(main_u)
geom.export_to_xml()

# OpenMC simulation parameters

lower_left = [-125, -125, -90]
upper_right = [125, 125, 90]
uniform_dist = openmc.stats.Box(lower_left, upper_right)
src = openmc.IndependentSource(space=uniform_dist, constraints={"fissionable": True})

settings = openmc.Settings()
settings.source = src
settings.batches = 100
settings.inactive = 50
settings.particles = 10000
settings.source_rejection_fraction = 0.01
settings.temperature = {'default': 800,
    'method': 'interpolation'
}

# ---------------- depletion ----------------
# Fuel volumes: pins per assembly x assemblies of each type x pin volume
pin_volume = np.pi * fuel_or.r**2 * (top.z0 - bottom.z0)
pins = 1 + sum(6 * i for i in range(1, 9))                  # 217
assemblies = [u for ring in core_lat.universes for u in ring]
fuel_fiss.volume = assemblies.count(main_fiss_u) * pins * pin_volume
fuel_fert.volume = assemblies.count(main_fert_u) * pins * pin_volume

model = openmc.Model(geom, materials_file, settings)

# "average" uses fission yields suited to the actual spectrum (the default is thermal)
op = openmc.deplete.CoupledOperator(model, CHAIN_FILE, fission_yield_mode="average")
print(f"Heavy metal: {op.heavy_metal / 1e6:.1f} t, "
      f"specific power: {POWER_MWTH * 1e6 / op.heavy_metal:.1f} W/gHM")

integrator = openmc.deplete.CECMIntegrator(
    op, TIME_STEPS, power=POWER_MWTH * 1e6, timestep_units="d")
integrator.integrate()

# ---------------- plot ----------------
results = openmc.deplete.Results("depletion_results.h5")
time, keff = results.get_keff(time_units="d")
k, sigma = keff[:, 0], keff[:, 1]

np.savetxt("keff_vs_time.csv", np.column_stack([time, k, sigma]),
           delimiter=",", comments="", header="time_days,keff,keff_std")

plt.errorbar(time, k, yerr=2 * sigma, fmt="o-", ms=4, capsize=2)
plt.axhline(1.0, color="gray", ls="--", label="k = 1")
plt.xlabel("Time at power [days]")
plt.ylabel("k-effective")
plt.title("SFR k-effective vs time (error bars: 2 sigma)")
plt.legend()
plt.grid(True)
plt.savefig("keff_vs_time.png", dpi=200, bbox_inches="tight")
