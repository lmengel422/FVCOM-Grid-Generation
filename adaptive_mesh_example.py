import gmsh

gmsh.initialize()
gmsh.model.add("adaptive_mesh")

# Define points with different characteristic lengths
# Smaller lc = finer mesh
gmsh.model.geo.addPoint(0, 0, 0, 0.05, 1)  # Fine mesh here
gmsh.model.geo.addPoint(2, 0, 0, 0.2, 2)   # Coarser mesh
gmsh.model.geo.addPoint(2, 2, 0, 0.2, 3)
gmsh.model.geo.addPoint(0, 2, 0, 0.05, 4)  # Fine mesh here

# Create boundary
gmsh.model.geo.addLine(1, 2, 1)
gmsh.model.geo.addLine(2, 3, 2)
gmsh.model.geo.addLine(3, 4, 3)
gmsh.model.geo.addLine(4, 1, 4)

gmsh.model.geo.addCurveLoop([1, 2, 3, 4], 1)
gmsh.model.geo.addPlaneSurface([1], 1)

gmsh.model.geo.synchronize()

# Generate mesh
gmsh.model.mesh.generate(2)

# Optimize mesh quality (optional)
gmsh.model.mesh.setOrder(2)  # Convert to second-order elements

# Save
gmsh.write("adaptive_mesh.msh")
gmsh.finalize()

print("Adaptive mesh generated: adaptive_mesh.msh")
