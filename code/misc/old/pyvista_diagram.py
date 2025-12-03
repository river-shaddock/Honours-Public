import pyvista as pv

ice = pv.Cylinder(center=(0,0,0.08/2),direction=(0,0,1),radius=0.23,height=0.08)
tank = pv.Cylinder(center=(0,0,-0.35/2+0.01),direction=(0,0,1),radius=0.4875,height=0.35)

plotter = pv.Plotter()
plotter.add_mesh(ice,color="white")
plotter.add_mesh(tank,opacity=0.2)

plotter.show()