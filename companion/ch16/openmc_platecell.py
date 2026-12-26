"""WE 16-2: an ILLUSTRATIVE OpenMC input for the HRR LEU half plate cell.

NOT RUN in this book: it needs OpenMC (https://openmc.org) and an HDF5
library processed from ENDF/B-VIII.0 (e.g. with NJOY via openmc.data).
Geometry and atom densities are the ANL benchmark cell (IAEA-TECDOC-233
App. F-1 Fig. 2 and Tables 4, 13). The book's own Monte Carlo (we2_cell.py)
runs the same geometry with the three-group teaching library instead.
"""
import openmc

# [start: input]
def build(particles=20000, inactive=30, active=200):
    meat = openmc.Material(name="meat UAlx-Al")
    meat.add_nuclide("U235", 2.25360e-3)        # atoms per barn-cm
    meat.add_nuclide("U238", 8.90050e-3)
    meat.add_nuclide("Al27", 3.81710e-2)
    meat.set_density("sum")
    clad = openmc.Material(name="clad Al")
    clad.add_nuclide("Al27", 6.0260e-2)
    clad.set_density("sum")
    water = openmc.Material(name="water")
    water.add_nuclide("H1", 6.6856e-2)
    water.add_nuclide("O16", 3.3428e-2)
    water.set_density("sum")
    water.add_s_alpha_beta("c_H_in_H2O")        # bound hydrogen in water
    extra = openmc.Material.mix_materials(
        [water, clad], [0.2561, 0.7439], "vo")  # XTRA region of ANL
    x = [0.0, 0.0255, 0.0635, 0.1750, 0.2152]   # region faces, cm
    planes = [openmc.XPlane(v) for v in x]
    planes[0].boundary_type = planes[-1].boundary_type = "reflective"
    mats = [meat, clad, water, extra]
    cells = [openmc.Cell(fill=m, region=+planes[i] & -planes[i + 1])
             for i, m in enumerate(mats)]
    model = openmc.Model(geometry=openmc.Geometry(cells),
                         materials=openmc.Materials(mats))
    model.settings.batches = inactive + active
    model.settings.inactive = inactive
    model.settings.particles = particles
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Box((0, -1, -1), (0.0255, 1, 1)))
    tally = openmc.Tally(name="spectrum")
    tally.filters = [openmc.CellFilter(cells),
                     openmc.EnergyFilter([0.0, 0.625, 5.53e3, 2.0e7])]
    tally.scores = ["flux"]
    model.tallies = [tally]
    return model
# [end: input]


if __name__ == "__main__":
    build().run()          # k-effective (here k-infinity) and the tally
