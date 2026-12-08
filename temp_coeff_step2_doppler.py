import openmc
import numpy as np
import matplotlib.pyplot as plt

openmc.config['cross_sections'] = "/home/andy/endfb-vii.1-hdf5/cross_sections.xml"

#----------------------------------------------------------------------------------
#STEP 2: fuel temperature (doppler) coefficient
#D&H ch 14 sec V.A and eq 14-30/14-33: alpha_T^F = (1/k) dk/dT_F ~ d(rho)/dT_F
#only the fuel temperature changes. coolant, clad, lead and b4c stay at the step 1
#reference values, same geometry, same rod position, same particles/batches.
#the 900 K point is the step 1 reference run, so only 600 K and 1200 K are run here.
#D&H says the coefficients are functions of temperature themselves, so 3 points
#gives the coefficient on each side of the reference and not just one number.
#----------------------------------------------------------------------------------

import os

#fuel temperatures to run (K). picked to sit on library temperatures
T_fuel_runs = [600.0, 1200.0]

#where the step 1 reference statepoint is
ref_statepoint = '../step1/statepoint.350.h5'

#reference temperatures (K)
T_fuel_ref = 900.0     #average fuel temp at power
T_cool_ref = 700.0     #average sodium temp (~430 C, between inlet and outlet)
T_struct_ref = 700.0   #clad, lead, b4c held at coolant temp

#reference densities (g/cm3)
rho_na_ref = 0.8513    #sodium at 700 K (given value)
rho_pb_ref = 10.545    #liquid lead at 700 K from rho = 11.441 - 1.2795e-3*T (lead melts at 600.6 K so it's liquid here)
#fuel, clad and b4c keep their as-built densities. their thermal expansion goes with the
#expansion coefficient (D&H sec V.C), not the temperature coefficients

#defining materials

#outer rings of fuel with fissionable material. some amount of pu240 to breed pu241.
#will evaluate later on whether a greater fertile load is needed

fuel_fert = openmc.Material(name='U-Pu-Zr')
fuel_fert.add_nuclide('Pu238', 0.040, 'wo')
fuel_fert.add_nuclide('Pu239', 0.030, 'wo')
fuel_fert.add_nuclide('Pu240', 0.05, 'wo')
fuel_fert.add_nuclide('Pu241', 0.030, 'wo')
fuel_fert.add_element('Zr', 0.10, 'wo')
fuel_fert.add_element('U', 0.75, 'wo')
fuel_fert.set_density('g/cm3', 16.0)
fuel_fert.temperature = T_fuel_ref

#basic uzr for inner fuel rings

fuel_fiss = openmc.Material(name="U-Zr")
fuel_fiss.add_element('U', 0.9, 'wo')
fuel_fiss.add_element('Zr', 0.1, 'wo')
fuel_fiss.set_density('g/cm3', 16.0)
fuel_fiss.temperature = T_fuel_ref

#sodium at operating temp (that's close to the melting point value)
#same material is used for the bond in the fuel-clad gap, like in the original model
coolant = openmc.Material(name='Sodium Coolant')
coolant.add_element('Na', 1.0)
coolant.set_density('g/cm3', rho_na_ref)
coolant.temperature = T_cool_ref

clad = openmc.Material(name='SS316 Cladding')
clad.set_density('g/cm3', 7.98)
clad.add_element('Fe', 0.655, 'wo')
clad.add_element('Cr', 0.170, 'wo')
clad.add_element('Ni', 0.120, 'wo')
clad.add_element('Mo', 0.025, 'wo')
clad.add_element('Mn', 0.020, 'wo')
clad.add_element('Si', 0.010, 'wo')
clad.temperature = T_struct_ref

#outermost rings of core are reflective material: lead

reflect = openmc.Material(name="Lead Reflector")
reflect.add_element('Pb', 1.0)
reflect.set_density('g/cm3', rho_pb_ref)
reflect.temperature = T_struct_ref

ctrl_rod = openmc.Material(name="B4C Control Rod")
ctrl_rod.add_nuclide('B10', 3.0, 'ao')
ctrl_rod.add_nuclide('B11', 1.0, 'ao')
ctrl_rod.add_element('C', 1.0, 'ao')
ctrl_rod.set_density('g/cm3', 2.52)
ctrl_rod.temperature = T_struct_ref


#export materials
materials_file = openmc.Materials([fuel_fiss, fuel_fert, coolant, clad, reflect, ctrl_rod])
materials_file.export_to_xml()

#begin defining geometries (unchanged from the group model)

#fuel element radii
fuel_or = openmc.ZCylinder(surface_id=1, r=0.943/2)
clad_ir = openmc.ZCylinder(surface_id=2, r=0.973/2)
clad_or = openmc.ZCylinder(surface_id=3, r=1.073/2)

#total reactor length of 4.9m
top = openmc.ZPlane(surface_id=4, z0=+100, boundary_type='vacuum')
bottom = openmc.ZPlane(surface_id=5, z0=-100, boundary_type='vacuum')

fuel_region = -fuel_or & -top & +bottom
gap_region  = +fuel_or & -clad_ir  & -top & +bottom
clad_region = +clad_ir & -clad_or  & -top & +bottom
#the sodum isn't technically used as a moderator, but the naming convention is convenient
moderator_region = +clad_or & -top & +bottom

#a cell can belong to only one universe, so each pin type gets its own fuel, gap, clad and sodium cells
def make_pin(fuel, universe_id, first_cell_id):
    c_fuel = openmc.Cell(cell_id=first_cell_id,     fill=fuel,    region=fuel_region)
    c_gap  = openmc.Cell(cell_id=first_cell_id + 1, fill=coolant, region=gap_region)
    c_clad = openmc.Cell(cell_id=first_cell_id + 2, fill=clad,    region=clad_region)
    c_na   = openmc.Cell(cell_id=first_cell_id + 3, fill=coolant, region=moderator_region)
    return openmc.Universe(universe_id=universe_id, cells=[c_fuel, c_gap, c_clad, c_na])

fiss_u = make_pin(fuel_fiss, 1, 31)   # cells 31-34
fert_u = make_pin(fuel_fert, 2, 35)   # cells 35-38

#fills space between fuel elements (or anything undefined) with sodium coolant
sodium_mod_cell = openmc.Cell(cell_id=6, fill=coolant)
sodium_mod_u = openmc.Universe(universe_id=3, cells=(sodium_mod_cell,))

#create a lattice for assemblies with
fiss_lat = openmc.HexLattice(lattice_id=101, name='fissionable assembly')
fiss_lat.center = (0., 0.)
fiss_lat.pitch = (21.08/17,)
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
out_fiss_surface = -openmc.model.HexagonalPrism(edge_length=12.1705, orientation='x')

# Fill a cell with the lattice. This cell is filled with the lattice and contained within the prism.
fiss_assembly = openmc.Cell(cell_id=7, fill=fiss_lat, region=out_fiss_surface & -top & +bottom)

# Fill a cell with a material that will surround the lattice
out_fiss_assembly  = openmc.Cell(cell_id=8, fill=coolant, region=~out_fiss_surface & -top & +bottom)

# Create a universe that contains both
main_fiss_u = openmc.Universe(universe_id=4, cells=[fiss_assembly, out_fiss_assembly])

# Define a lattice for outer assemblies
fert_lat = openmc.HexLattice(lattice_id=102, name='fertile assembly')
fert_lat.center = (0., 0.)
fert_lat.pitch = (21.08/17,)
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
outer_fert_surface = -openmc.model.HexagonalPrism(edge_length=12.1705)

#fill a cell with lattice = assembly
fert_assembly = openmc.Cell(cell_id=9, fill=fert_lat, region=outer_fert_surface & -top & +bottom)

#fill outside prism with sodium coolant
out_fert_assembly  = openmc.Cell(cell_id=10, fill=coolant,  region=~outer_fert_surface & -top & +bottom)

#universe creation for fertile assembly
main_fert_u = openmc.Universe(universe_id=5, cells=[fert_assembly, out_fert_assembly])


#control rod lattice
#rods stay at the same position for every temperature run so only temperature changes.
#if we get the critical rod position later, change rod_tip_z here and rerun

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
core_lat.pitch = (21.08,)
core_lat.outer = sodium_mod_u

#rings of assemblies for filling core

ring_six = [ref_u] * 30
ring_five = [main_fert_u] * 24
ring_four = ([main_fert_u]*3 + [ctrl_u] + [main_fert_u]*2)*3
ring_three = [main_fiss_u]*12
ring_two = [main_fiss_u]*6
ring_one = [main_fiss_u]*1


outer_core_surface = -openmc.model.HexagonalPrism(edge_length=120.0, boundary_type='vacuum')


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
#more particles than before: the temperature effects are only tens to hundreds of pcm,
#so k needs an uncertainty of ~10-20 pcm or the differences get lost in the noise.
#try a short run first (e.g. 10000 particles, 150 batches) to check timing
settings.batches = 350
settings.inactive = 50
settings.particles = 50000
settings.source_rejection_fraction = 0.01

#interpolate cross sections between library temperatures instead of snapping to the nearest one
settings.temperature = {'method': 'interpolation'}

#build the model once, then only change the fuel temperature between runs
model = openmc.Model(geometry=geom, materials=materials_file, settings=settings)

k_runs = {}
for T_F in T_fuel_runs:
    fuel_fiss.temperature = T_F
    fuel_fert.temperature = T_F
    #each run gets its own folder so nothing overwrites the reference
    run_dir = f'fuel_{int(T_F)}K'
    os.makedirs(run_dir, exist_ok=True)
    sp_path = model.run(cwd=run_dir)
    with openmc.StatePoint(sp_path) as sp:
        k_runs[T_F] = sp.keff
    print(f'T_fuel = {T_F} K: k = {k_runs[T_F].nominal_value:.5f} +/- {k_runs[T_F].std_dev:.5f}')

#put the fuel back to the reference temperature
fuel_fiss.temperature = T_fuel_ref
fuel_fert.temperature = T_fuel_ref

#reference k from step 1 (900 K fuel)
with openmc.StatePoint(ref_statepoint) as sp:
    k_runs[T_fuel_ref] = sp.keff

#table of k_eff vs T_F (D&H sec V.D), reactivity rho = (k-1)/k
temps = sorted(k_runs)
rho = {T: (k_runs[T] - 1) / k_runs[T] for T in temps}

lines = ['STEP 2 - fuel temperature (doppler) coefficient',
         f'T_coolant = {T_cool_ref} K, rho_Na = {rho_na_ref} g/cm3, rod_tip_z = {rod_tip_z} cm',
         f'particles = {settings.particles}, batches = {settings.batches}, inactive = {settings.inactive}',
         '',
         'T_fuel (K)   k_eff                  rho (pcm)']
for T in temps:
    k = k_runs[T]
    lines.append(f'{T:8.0f}     {k.nominal_value:.5f} +/- {k.std_dev:.5f}    '
                 f'{1e5*rho[T].nominal_value:8.1f} +/- {1e5*rho[T].std_dev:.1f}')

#coefficient over each interval: alpha = (rho_2 - rho_1)/(T_2 - T_1)
lines.append('')
lines.append('alpha_T^F = d(rho)/dT_F (pcm/K)')
for T1, T2 in zip(temps[:-1], temps[1:]):
    a = 1e5 * (rho[T2] - rho[T1]) / (T2 - T1)
    lines.append(f'  {T1:.0f} -> {T2:.0f} K: {a.nominal_value:7.3f} +/- {a.std_dev:.3f}')
#at the reference temperature, using the points on both sides
a_ref = 1e5 * (rho[temps[-1]] - rho[temps[0]]) / (temps[-1] - temps[0])
lines.append(f'  at {T_fuel_ref:.0f} K ({temps[0]:.0f} -> {temps[-1]:.0f} K): '
             f'{a_ref.nominal_value:7.3f} +/- {a_ref.std_dev:.3f}')

print('\n'.join(lines))
open('step2_doppler_results.txt', 'w').write('\n'.join(lines) + '\n')
