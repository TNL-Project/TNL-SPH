import json
import os

import numpy as np

ini_replacements = [
   # (placeholder,                          setup key,                  format spec)
   ("placeholderSearchRadius",              "search_radius",            ""),
   ("placeholderDomainOrigin-x",            "domain_origin_x",          ".7f"),
   ("placeholderDomainOrigin-y",            "domain_origin_y",          ".7f"),
   ("placeholderDomainOrigin-z",            "domain_origin_z",          ".7f"),
   ("placeholderDomainSize-x",              "domain_size_x",            ".7f"),
   ("placeholderDomainSize-y",              "domain_size_y",            ".7f"),
   ("placeholderDomainSize-z",              "domain_size_z",            ".7f"),
   ("placeholderInitParticleDistance",      "dp",                       ""),
   ("placeholderSmoothingLength",           "smoothing_length",         ""),
   ("placeholderMass",                      "particle_mass",            ""),
   ("placeholderBoundaryMass",              "particle_mass",            ""),
   ("placeholderBoundaryElementSize",       "boundary_element_size",    ""),
   ("placeholderSpeedOfSound",              "speed_of_sound",           ""),
   ("placeholderDensity",                   "density",                  ""),
   ("placeholderTimeStep",                  "time_step",                ""),
   ("placeholderNumberOfSubdomains",        "number_of_subdomains",     ""),
   ("placeholderCFL",                       "cfl",                      ""),
   ("placeholderAlpha",                     "alpha",                    ""),
   ("placeholderDynamicViscosity",          "dynamic_viscosity",        ""),
   ("placeholderFluidParticles",            "fluid_n",                  ""),
   ("placeholderAllocatedFluidParticles",   "allocated_fluid_n",        ""),
   ("placeholderBoundaryParticles",         "boundary_n",               ""),
   ("placeholderAllocatedBoundaryParticles","allocated_boundary_n",     ""),
   ("placeholderSubdomains-x",              "subdomains_x",             ""),
   ("placeholderSubdomains-y",              "subdomains_y",             ""),
   ("placeholderSubdomains-z",              "subdomains_z",             ""),
   ("placeholderBccElasticFact",            "bcc_elastic_fact",         ""),
   ("placeholderBccRboxFact",               "bcc_rbox_fact",            ""),
   ("placeholderBccMindistFact",            "bcc_mindist_fact",         ""),
   ("placeholderBackroundPressure",         "background_pressure",      ""),
   ("placeholderFilteringInterval",         "filtering_steps_interval", ""),
   ("placeholderSpeedOfSoundBulk",          "speed_of_sound_bulk",      ""),
   ("placeholderSpeedOfSoundShear",         "speed_of_sound_shear",     ""),
   ("placeholderTau",                       "tau",                      ""),
]

header_replacements = [
   # (placeholder,                          setup key,                  format spec)
   ("#placeholderBoundaryConditionsType",   "bc_type",                  ""),
   ("#placeholderBoundaryCorrection",       "bc_correction",            ""),
   ("#placeholderDiffusiveTerm",            "diffusive_term",           ""),
   ("#placeholderViscosTerm",               "viscous_term",             ""),
   ("#placeholderTimeIntegration",          "time_integration",         ""),
   ("#placeholderPressureGradient",         "grad_p",                   ""),
   ("#placeholderPst",                      "pst",                      ""),
   ("#placeholderDensityFilter",            "density_filter",           ""),
]

mt_repmacements = [
   # (placeholder,                          setup key,                  format spec)
   ("placeholderInitParticleDistance",      "dp",                       ""),
   ("placeholderSmoothingLength",           "smoothing_length",         ""),
]

def safe_replace(text: str, replacements: list, setup: dict) -> str:
   for placeholder, key, fmt in replacements:
      value = setup.get(key)
      if value is not None:
         text = text.replace(placeholder, format(value, fmt))
   return text

def _prepare_config_setup(setup: dict) -> dict:
   cfg_setup = dict(setup)
   if "fluid_n" not in cfg_setup and "fluid_points_count" in cfg_setup:
      cfg_setup["fluid_n"] = cfg_setup["fluid_points_count"]
   if "smoothing_length" not in cfg_setup and "smoothing_lenght" in cfg_setup:
      cfg_setup["smoothing_length"] = cfg_setup["smoothing_lenght"]
   cfg_setup.setdefault("allocated_fluid_n", cfg_setup.get("fluid_n", 0))
   cfg_setup.setdefault("allocated_boundary_n", cfg_setup.get("boundary_n", 0))
   cfg_setup.setdefault("boundary_element_size", 0)
   return cfg_setup


def _write_config(template_path: str, output_path: str, setup: dict, replacements: list) -> None:
   with open(template_path, "r") as f:
      cfg = safe_replace(f.read(), replacements, setup)
   with open(output_path, "w") as f:
      f.write(cfg)


def write_simulation_params(setup: dict) -> None:
   cfg_setup = _prepare_config_setup(setup)
   with open("template/config_template.jsonc", "r") as f:
      cfg = safe_replace(f.read(), ini_replacements, cfg_setup)

   # Handle the open-boundary-patches count placeholder. When patches exist,
   # emit a valid JSONC reference to the external open-boundary config file.
   if "placeholderNumberOfOpenBoundaryPatches" in cfg:
      patches = cfg_setup.get("open_boundary_patches", [])
      if len(patches) > 0:
         obc_block = f'{len(patches)},\n    "openBoundaryConfig": "sources/config-open-boundary.jsonc"'
      else:
         obc_block = "0"
      cfg = cfg.replace("placeholderNumberOfOpenBoundaryPatches", obc_block)

   with open("sources/config.jsonc", "w") as f:
      f.write(cfg)

   if os.path.exists("template/config_template.h"):
      with open("template/config_template.h", "r") as f:
         hdr = safe_replace(f.read(), header_replacements, setup)
      with open("template/config.h", "w") as f:
         f.write(hdr)


def write_filebased_simulation_params(setup: dict) -> None:
   _write_config(
      "template/config_filebased_template.jsonc",
      "sources/config_filebased.jsonc",
      _prepare_config_setup(setup),
      ini_replacements,
   )


def write_periodic_boundary_params(
   setup: dict,
   output_path: str = "sources/config-periodic-boundary.jsonc",
   particles_filename_pattern: str = "sources/openchannel_{patch}.vtk",
) -> None:
   patches = setup.get("periodic_boundary_patches", [])
   if not patches:
      with open(output_path, "w") as f:
         f.write("{}\n")
      return

   dp = setup["dp"]
   pad = 4 * " "
   lines = ["{", f'{pad}"buffers": {{']
   for i, patch in enumerate(patches, start=1):
      n = int(setup[f"{patch}_n"])
      allocated_n = int(setup.get(f"allocated_{patch}_n", 2 * n))
      paired_buffer = i % len(patches) + 1
      orientation_x = float(setup.get(f"{patch}_orientation_x", 0.0))
      orientation_y = float(setup.get(f"{patch}_orientation_y", 0.0))
      position_x = float(setup[f"{patch}_position_x"]) + orientation_x * dp / 2
      position_y = float(setup[f"{patch}_position_y"])
      position2_y = position_y + float(setup[f"{patch}_height"]) - dp / 2
      width = float(setup[f"{patch}_width"])
      shift_x = float(setup.get(f"{patch}_shift_vector_x", 0.0))
      shift_y = float(setup.get(f"{patch}_shift_vector_y", 0.0))

      buffer_lines = [
         f"// Buffer {i} - {patch}",
         '"type": "periodic",',
         f'"pairedPeriodicBuffer": {paired_buffer},',
         f'"particles": "{particles_filename_pattern.format(patch=patch)}",',
         f'"numberOfParticles": {n},',
         f'"numberOfAllocatedParticles": {allocated_n},',
         f'"identifier": "{patch}",',
         f'"orientation-x": {orientation_x:.7f},',
         f'"orientation-y": {orientation_y:.7f},',
         f'"position1-x": {position_x:.7f},',
         f'"position1-y": {position_y:.7f},',
         f'"position2-x": {position_x:.7f},',
         f'"position2-y": {position2_y:.7f},',
         f'"bufferWidth": {width:.7f},',
         f'"shiftVector-x": {shift_x:.7f},',
         f'"shiftVector-y": {shift_y:.7f}',
      ]
      lines.append(f'{2 * pad}"buffer{i}": {{')
      lines.extend(3 * pad + line for line in buffer_lines)
      lines.append(f"{2 * pad}}},")

   lines[-1] = lines[-1][:-1]
   lines.extend((f"{pad}}}", "}"))
   with open(output_path, "w") as f:
      f.write("\n".join(lines) + "\n")

def write_open_boundary_params(
   setup: dict,
   output_path: str = "sources/config-open-boundary.jsonc",
   particles_filename_pattern: str = "sources/{patch}.vtk",
) -> None:
   """Write one JSONC buffer block per patch in ``open_boundary_patches``."""
   patches = setup.get("open_boundary_patches", [])
   if not patches:
      with open(output_path, "w") as f:
         f.write("{}\n")
      return

   pad = 4 * " "
   lines = ["{"]
   lines.append(f'{pad}"buffers": {{')
   for i, patch in enumerate(patches, start=1):
      n = int(setup.get(f"{patch}_n", 0))
      allocated_n = int(setup.get(f"allocated_{patch}_n", 2 * n))

      orientation = {ax: float(setup.get(f"{patch}_orientation_{ax}", 0.0)) for ax in "xyz"}
      position = {ax: float(setup.get(f"{patch}_position_{ax}", 0.0)) for ax in "xyz"}
      size = {ax: float(setup.get(f"{patch}_size_{ax}", 0.0)) for ax in "xyz"}
      velocity = {ax: float(setup.get(f"{patch}_velocity_{ax}", 0.0)) for ax in "xyz"}
      width = float(setup.get(f"{patch}_width", 0.0))
      density = float(setup.get("density", 0.0))

      patch_type = setup.get(f"{patch}_type", patch)
      default_rho_bc = "fixed" if patch_type == "inlet" else "extrapolated"
      default_v_bc = "fixed" if patch_type == "inlet" else "extrapolated"
      rho_bc = setup.get(f"{patch}_rho_bc", default_rho_bc)
      v_bc = setup.get(f"{patch}_v_bc", default_v_bc)

      buffer_lines = []
      buffer_lines.append(f"// Buffer {i} - {patch}")
      buffer_lines.append(f'"particles": "{particles_filename_pattern.format(patch=patch)}",')
      buffer_lines.append(f'"numberOfParticles": {n},')
      buffer_lines.append(f'"numberOfAllocatedParticles": {allocated_n},')
      buffer_lines.append(f'"type": "{patch_type}",')
      buffer_lines.append(f'"identifier": "{patch}",')
      for ax in "xyz":
         buffer_lines.append(f'"orientation-{ax}": {orientation[ax]:.7f},')
      for ax in "xyz":
         buffer_lines.append(f'"position1-{ax}": {position[ax]:.7f},')
      for ax in "xyz":
         buffer_lines.append(f'"position2-{ax}": {position[ax] + size[ax]:.7f},')
      buffer_lines.append(f'"bufferWidth": {width:.7f},')
      buffer_lines.append(f'"rho_bc": "{rho_bc}",')
      buffer_lines.append(f'"density": {density:.7f},')
      buffer_lines.append(f'"v_bc": "{v_bc}",')
      for ax in "xyz":
         buffer_lines.append(f'"velocity-{ax}": {velocity[ax]:.7f},')
      if patch_type == "outlet":
         buffer_lines.append('"extrapolationDetTreshold": 1e3,')

      if buffer_lines[-1].endswith(","):
         buffer_lines[-1] = buffer_lines[-1][:-1]
      lines.append(f'{2 * pad}"buffer{i}": {{')
      lines.extend(3 * pad + line for line in buffer_lines)
      lines.append(f"{2 * pad}}},")

   lines[-1] = lines[-1][:-1]
   lines.append(f"{pad}}}")
   lines.append("}")

   with open(output_path, "w") as f:
      f.write("\n".join(lines) + "\n")


def write_measuretool_params(setup: dict) -> None:
   _write_config(
      "template/config-measuretool_template.jsonc",
      "sources/config-measuretool.jsonc",
      setup,
      mt_repmacements,
   )


def write_user_defined_params(setup: dict, udp_replacements=None) -> None:
   replacements = [] if udp_replacements is None else udp_replacements
   _write_config(
      "template/config-user-defined_template.jsonc",
      "sources/config-user-defined.jsonc",
      setup,
      replacements,
   )

def save_params_to_json(data: dict, filename: str):
   #FIX: We need to somehow deal with the
   def json_converter(obj):
      if isinstance(obj, np.generic):  # np.float32, np.int64, np.bool_, ...
         return obj.item()             # Convert to native Python type
      if isinstance(obj, np.ndarray):
         return obj.tolist()           # Convert arrays to lists
      if callable(obj):
         return None                   # Skip functions (velocity profiles, ...)
      raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")

   with open(filename, "w") as f:
      json.dump(data, f, indent=4, default=json_converter)
