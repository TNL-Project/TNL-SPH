#! /usr/bin/env python3

import numpy as np
import sys
import subprocess
sys.path.append('../../../src/tools')
import saveParticlesVTK
import readVtkParticles
import normalizeVectors
import writeInitConfigFile as cf
import computeDomainSize

def generate_geometry_with_dualsphysics_gencase( dp ):
    subprocess.check_call( [ './generateGeometryWithDualSPHysicsGenCase.sh', str( dp ) ], cwd='./template/generateGeometryWithDualSPHysicsGenCase/' )

def process_dam_break_fluid_particles( setup ):
    r, data = readVtkParticles.read_vtk_particles( f'./sources/genCaseGeometries/dambreak_fluid_dp{setup[ "dp" ]}.vtk' )

    fluid_n = len( r )
    fluid_r = r
    fluid_v = np.array( data[ 'Vel' ], dtype=float )
    fluid_rho = data[ 'Rhop' ]
    fluid_p = np.zeros( fluid_n )
    fluid_ptype = np.zeros( fluid_n )

    fluidToWrite = saveParticlesVTK.create_pointcloud_polydata( fluid_r, fluid_v, fluid_rho, fluid_p, fluid_ptype )
    saveParticlesVTK.save_polydata( fluidToWrite, "sources/dambreak_fluid.vtk" )
    setup[ "fluid_n" ] = fluid_n

def process_dam_break_boundary_particles( setup ):
    r, data = readVtkParticles.read_vtk_particles( f'./sources/genCaseGeometries/dambreak_bound_dp{setup[ "dp" ]}.vtk' )

    box_n = len( r )
    box_r = r
    box_v = np.zeros( ( box_n, 3 ) )
    box_rho = setup[ 'density' ] * np.ones( box_n )
    box_p = np.zeros( box_n )
    box_elementSizes = ( setup[ "dp" ]**2 ) * np.ones( box_n )
    box_ptype = np.zeros( box_n )
    box_normals = np.array( data[ 'Normal' ], dtype=float )
    # scale normals
    box_normals, zero_normals_count = normalizeVectors.normalize_vectors( box_normals )
    print( f"- Number of undefined normals: {zero_normals_count}." )

    boundToWrite = saveParticlesVTK.create_pointcloud_polydata( box_r, box_v, box_rho, box_p, box_ptype, normals=box_normals,
                                                                elementSize=box_elementSizes )
    saveParticlesVTK.save_polydata( boundToWrite, "sources/dambreak_boundary.vtk" )

    setup[ "boundary_n" ] = box_n
    setup[ "domain_origin_x" ] = min( r[ :, 0 ] )
    setup[ "domain_origin_y" ] = min( r[ :, 1 ] )
    setup[ "domain_origin_z" ] = min( r[ :, 2 ] )
    setup[ "domain_end_x" ] = max( r[ :, 0 ] )
    setup[ "domain_end_y" ] = max( r[ :, 1 ] )
    setup[ "domain_end_z" ] = max( r[ :, 2 ] )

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
    g.add_argument("--cfl", type=float, default=0.1, help="referential density of the fluid")
    g.add_argument("--bc-type", type=str, default="BIConservative_numeric", help="type of solid walls boundary conditions")
    g.add_argument("--bc-correction", type=str, default="ElasticBounce", help="non-penetrable bc correction")
    g.add_argument("--diffusive-term", type=str, default="MolteniDiffusiveTerm", help="type of solid walls boundary conditions")
    g.add_argument("--viscous-term", type=str, default="PhysicalViscosity_MGVT", help="type of solid walls boundary conditions")
    g.add_argument("--alpha", type=float, default=0.02, help="artificial vicosity parameter")
    g.add_argument("--dynamic-viscosity", type=float, default=0.001, help="dynamic viscosity")
    g.add_argument("--time-integration", type=str, default="VerletScheme", help="time integration scheme")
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
        "boundary_element_size" : args.dp * args.dp,
        "smoothing_length" : args.h_coef * args.dp,
        "search_radius" : 2 * args.h_coef * args.dp,
        "time_step" : args.cfl * ( args.h_coef * args.dp ) / args.speed_of_sound,
        "alpha" : args.alpha,
        "dynamic_viscosity" : args.dynamic_viscosity,
        # terms and formulations
        "bc_type" : args.bc_type,
        "bc_correction" : args.bc_correction,
        "diffusive_term" : args.diffusive_term,
        "viscous_term" : args.viscous_term,
        "time_integration" : args.time_integration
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
    cf.write_filebased_simulation_params( dambreak_setup )

    # setup measuretool
    cf.write_measuretool_params( dambreak_setup )
