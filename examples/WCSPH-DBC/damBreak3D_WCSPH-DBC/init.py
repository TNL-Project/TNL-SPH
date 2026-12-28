#! /usr/bin/env python3

import numpy as np
import sys
import subprocess
sys.path.append('../../../src/tools')
import saveParticlesVTK
import vtk
from vtk.numpy_interface import dataset_adapter as dsa
import writeInitConfigFile as cf
import computeDomainSize

def generate_geometry_with_dualsphysics_gencase( dp ):
    subprocess.check_call( [ './generateGeometryWithDualSPHysicsGenCase.sh', str( dp ) ],
                           cwd='./template/generateGeometryWithDualSPHysicsGenCase/' )

def process_dam_break_fluid_particles( setup ):
    reader = vtk.vtkPolyDataReader()
    reader.SetFileName( f'./sources/genCaseGeometries/dambreak_fluid_dp{setup[ "dp" ]}.vtk' )
    reader.ReadAllScalarsOn()
    reader.ReadAllVectorsOn()
    reader.Update()

    polydata = reader.GetOutput()
    np_points_fluid = dsa.WrapDataObject( polydata ).Points

    fluid_n = len( np_points_fluid )
    fluid_r = np.array( np_points_fluid, dtype=float ) #!!
    fluid_v = np.array( dsa.WrapDataObject( polydata ).PointData[ 'Vel' ], dtype=float )
    fluid_rho = np.array( dsa.WrapDataObject( polydata ).PointData[ 'Rhop' ] )
    fluid_p = np.zeros( fluid_n )
    fluid_ptype = np.zeros( fluid_n )

    fluidToWrite = saveParticlesVTK.create_pointcloud_polydata( fluid_r, fluid_v, fluid_rho, fluid_p, fluid_ptype )
    saveParticlesVTK.save_polydata( fluidToWrite, "sources/dambreak_fluid.vtk" )
    setup[ "fluid_n" ] = fluid_n

def process_dam_break_boundary_particles( setup ):
    reader = vtk.vtkPolyDataReader()
    reader.SetFileName( f'./sources/genCaseGeometries/dambreak_bound_dp{setup[ "dp" ]}.vtk' )
    reader.ReadAllScalarsOn()
    reader.ReadAllVectorsOn()
    reader.Update()

    polydata = reader.GetOutput()
    np_points_box = dsa.WrapDataObject( polydata ).Points

    box_n = len( np_points_box )
    box_r = np.array( np_points_box, dtype=float ) #!!
    box_v = np.zeros( ( box_n, 3 ) )
    box_rho = setup[ 'density' ] * np.ones( box_n )
    box_p = np.zeros( box_n )
    box_ptype = np.zeros( box_n )
    box_normals = np.array( dsa.WrapDataObject( polydata ).PointData[ 'Normal' ], dtype=float )
    box_ghostNodes = box_r + 2 * box_normals

    # scale normals to unit size
    for i in range( 0, len( box_normals ) ):
        box_normals[ i ] = box_normals[ i ] / np.linalg.norm( box_normals[ i, : ] )

    boundToWrite = saveParticlesVTK.create_pointcloud_polydata(
                    box_r,
                    box_v,
                    box_rho,
                    box_p,
                    box_ptype,
                    ghostNodes=box_ghostNodes,
                    normals=box_normals )
    saveParticlesVTK.save_polydata( boundToWrite, "sources/dambreak_boundary.vtk" )

    setup[ "boundary_n" ] = box_n
    setup[ "domain_origin_x" ] = min( np_points_box[ :, 0 ] )
    setup[ "domain_origin_y" ] = min( np_points_box[ :, 1 ] )
    setup[ "domain_origin_z" ] = min( np_points_box[ :, 2 ] )
    setup[ "domain_end_x" ] = max( np_points_box[ :, 0 ] )
    setup[ "domain_end_y" ] = max( np_points_box[ :, 1 ] )
    setup[ "domain_end_z" ] = max( np_points_box[ :, 2 ] )

if __name__ == "__main__":
    import sys
    import argparse
    import os
    from pprint import pprint

    argparser = argparse.ArgumentParser(description="Heat equation example initial condition generator")
    g = argparser.add_argument_group("resolution parameters")
    g.add_argument("--dp", type=float, default=0.02, help="initial distance between particles")
    g.add_argument("--h-coef", type=float, default=2, help="smoothing length coefficient")
    g = argparser.add_argument_group("simulation parameters")
    g.add_argument("--density", type=float, default=1000, help="referential density of the fluid")
    g.add_argument("--speed-of-sound", type=float, default=45.17, help="speed of sound")
    g.add_argument("--cfl", type=float, default=0.2, help="referential density of the fluid")
    g.add_argument("--bc-type", type=str, default="DBC", help="type of solid walls boundary conditions")
    g.add_argument("--diffusive-term", type=str, default="MolteniDiffusiveTerm", help="type of solid walls boundary conditions")
    g.add_argument("--viscous-term", type=str, default="ArtificialViscosity", help="type of solid walls boundary conditions")
    g.add_argument("--alpha", type=float, default=0.02, help="artificial vicosity parameter")
    g.add_argument("--dynamic-viscosity", type=float, default=0.001, help="dynamic viscosity")
    g = argparser.add_argument_group("control initialization")
    g.add_argument( '--generate-geometry', default=True, action=argparse.BooleanOptionalAction, help="generate new geometry with gencase" )

    args = argparser.parse_args()

    dambreak_setup = {
        # general parameteres
        "dp" : args.dp,
        "h_coef" : args.h_coef,
        "density" : args.density,
        "speed_of_sound" : args.speed_of_sound,
        "cfl" : args.cfl,
        "particle_mass" : args.density * ( args.dp * args.dp * args.dp ),
        "smoothing_length" : args.h_coef * args.dp,
        "search_radius" : 2 * args.h_coef * args.dp,
        "time_step" : args.cfl * ( args.h_coef * args.dp ) / args.speed_of_sound,
        "alpha" : args.alpha,
        "dynamic_viscosity" : args.dynamic_viscosity,
        # terms and formulations
        "bc_type" : args.bc_type,
        "diffusive_term" : args.diffusive_term,
        "viscous_term" : args.viscous_term
    }

    # create necessary folders
    resultsPath = r'./results'
    if not os.path.exists( resultsPath ):
        os.makedirs( resultsPath )

    sourcesPath = r'./sources'
    if not os.path.exists( sourcesPath ):
        os.makedirs( sourcesPath )

    # generate particles using DualSPHysics genCase
    if args.generate_geometry:
        generate_geometry_with_dualsphysics_gencase( dambreak_setup[ "dp" ] )

    # generate particles
    process_dam_break_fluid_particles( dambreak_setup )
    process_dam_break_boundary_particles( dambreak_setup )

    # setup parameters
    computeDomainSize.compute_domain_size( dambreak_setup )

    # write simulation params
    pprint( dambreak_setup )
    cf.write_simulation_params( dambreak_setup )

    # setup measuretool
    cf.write_measuretool_params( dambreak_setup )
