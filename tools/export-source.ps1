$ErrorActionPreference = 'Stop'
Add-Type -AssemblyName System.IO.Compression.FileSystem
Add-Type -AssemblyName System.IO.Compression

# Explicit file list: new files require review before they can be published.
$files = @(
  '.gitattributes', '.gitignore', '.github/workflows/windows-package.yml', 'CMakeLists.txt', 'VERSION', 'README.md', 'CHANGELOG.md',
  'tools/build.cmd', 'tools/test.cmd', 'tools/package.ps1', 'tools/export-source.ps1',
  'tools/portable-files.txt',
  'src/calculation_budget.hpp', 'src/cli.cpp', 'src/command.cpp', 'src/command.hpp', 'src/dos_parser.cpp',
  'src/condensed_tp.hpp', 'src/condensed_tp.cpp',
  'src/condensed_tv.hpp', 'src/condensed_tv.cpp', 'src/ternary_saturation.cpp', 'src/centered_determinant.hpp',
  'src/phase_balances.hpp', 'src/phase_balances.cpp',
  'src/dos_coordinate.hpp', 'src/dos_parser.hpp', 'src/dos_report.cpp', 'src/dos_report.hpp', 'src/elements.hpp', 'src/equilibrium.cpp', 'src/equilibrium_probe.hpp',
  'src/entropy_balance.hpp', 'src/fixed_charge_check.hpp', 'src/trace_probes.hpp', 'src/grid_view.hpp', 'src/gui.cpp', 'src/hp.cpp', 'src/material.cpp', 'src/material.hpp',
  'src/nasa_data.inc', 'src/nasa_element_phases.inc', 'src/nasa_compound_phases.inc', 'src/atomic_masses.inc', 'src/astra_atomic_masses.inc', 'src/phase_grid.cpp', 'src/phase_grid.hpp', 'src/ps.cpp', 'src/ps.hpp', 'src/relaxation.cpp',
  'src/relaxation.hpp', 'src/segment_search.cpp', 'src/segment_search.hpp', 'src/segment_execute.cpp', 'src/segment_execute.hpp', 'src/segment_report.cpp', 'src/segment_report.hpp', 'src/series.cpp', 'src/species_catalog.cpp', 'src/species_catalog.hpp',
  'src/thermo.cpp', 'src/thermo.hpp', 'src/uv.cpp', 'src/vs.cpp', 'src/vs.hpp', 'src/transport.cpp', 'src/transport.hpp', 'src/ideal_equilibrium.cpp', 'src/ideal_equilibrium.hpp', 'src/ion_ideal_equilibrium.cpp', 'src/ion_ideal_equilibrium.hpp', 'src/mx_saturation.hpp', 'src/mx_binary_activity.hpp', 'src/mx_balance_projection.hpp', 'src/mx_gas_traces.hpp', 'src/mx_diluted_traces.hpp', 'src/mx_closed_phases.hpp', 'src/mx_fixed_gas.hpp', 'src/mx_resolver.cpp', 'src/mx_resolver.hpp', 'src/mx_ps.cpp', 'src/mx_ps.hpp', 'src/mx_tv.cpp', 'src/mx_tv.hpp',
  'src/transport_data.cpp', 'src/transport_data.hpp', 'src/transport_data.inc',
  'src/empirical_mx.hpp', 'src/empirical_mx.cpp', 'tests/empirical_mx_tests.cpp', 'tests/empirical_mx_test_hook.hpp', 'tests/empirical_mx_cantera.py',
  'src/empirical_mx_inverse.hpp', 'src/empirical_mx_inverse.cpp', 'tests/empirical_mx_inverse_tests.cpp', 'tests/empirical_mx_inverse_test_hook.hpp', 'tests/empirical_mx_inverse_cantera.py',
  'src/formula_spelling.hpp', 'src/astra_thermo.cpp', 'src/astra_thermo.hpp', 'tests/astra_thermo_tests.cpp', 'tests/dos_inbibl_oracle.py',
  'src/exact_trace_balance.cpp', 'src/exact_trace_balance.hpp',
  'tests/exact_trace_balance_tests.cpp', 'tests/exact_trace_balance_diagnostic.cpp',
  'tests/exact_trace_balance_oracle.py', 'tests/exact_trace_balance_deep_oracle.py',
  'tests/exact_trace_multiply_diagnostic.cpp', 'tests/exact_trace_multiply_oracle.py',
  'tests/fixtures/exact_trace_balance_n3.json',
  'tests/dos_incomp_cantera.py',
  'tests/dos_incomp_add_oracle.py',
  'src/ion_mx_inverse.cpp', 'src/ion_mx_inverse.hpp', 'src/mx_volume_inverse.cpp', 'src/mx_volume_inverse.hpp',
  'tests/ion_mx_inverse_tests.cpp', 'tests/mx_volume_inverse_tests.cpp', 'tests/dos_mx_inverse_cantera.py',
  'src/pure_ps.cpp', 'src/pure_ps.hpp', 'tests/pure_ps_tests.cpp', 'tests/dos_pure_ps_cantera.py', 'tests/pure_ps_local_tests.cpp', 'tests/pure_ps_local_test_hook.hpp',
  'tests/nasa_alcl_tests.cpp', 'tests/nasa_alcl_cantera.py',
  'tests/nasa_al2_equilibrium_cantera.py',
  'tests/dos_example7_tp_cantera.py',
  'tests/dos_example7_full_cantera.py',
  'tests/dos_example8_cantera.py',
  'tests/nasa_sf_cantera.py',
  'tests/nasa_example_gases_cantera.py',
  'src/nozzle.hpp', 'src/nozzle.cpp', 'src/shock.hpp', 'src/shock.cpp',
  'src/nozzle_throat.hpp', 'src/nozzle_throat.cpp', 'tests/nozzle_throat_tests.cpp',
  'src/nozzle_area.hpp', 'src/nozzle_area.cpp', 'tests/nozzle_area_tests.cpp',
  'src/nozzle_temperature.hpp', 'src/nozzle_temperature.cpp', 'src/flow_fixed.hpp',
  'src/nozzle_saturation.hpp', 'src/nozzle_saturation.cpp',
  'tests/nozzle_chamber_cli.py', 'tests/nozzle_sodium_cantera.py',
  'src/nozzle_frozen.hpp', 'src/nozzle_frozen.cpp', 'tests/nozzle_frozen_tests.cpp',
  'tests/nozzle_frozen_throat_tests.cpp', 'tests/dos_frozen_throat_cantera.py',
  'tests/nozzle_frozen_tfr_tests.cpp', 'tests/dos_frozen_tfr_cantera.py',
  'tests/nozzle_frozen_tfr_critical_tests.cpp', 'tests/dos_frozen_tfr_critical_cantera.py',
  'src/nozzle_condensed.hpp', 'src/nozzle_condensed.cpp', 'tests/nozzle_condensed_tests.cpp',
  'src/nozzle_condensed_throat.hpp', 'src/nozzle_condensed_throat.cpp', 'tests/nozzle_condensed_throat_tests.cpp', 'tests/nozzle_condensed_throat_fixture.cpp', 'tests/nozzle_condensed_throat_cantera.py',
  'src/nosol_data.hpp', 'src/nosol_data.cpp', 'tests/nosol_data_tests.cpp',
  'tests/nosol_nozzle_positive_tests.cpp', 'tests/nosol_nozzle_positive_cantera.py',
  'src/shock_temperature_segments.hpp', 'src/shock_temperature_segments.cpp', 'tests/shock_temperature_segments_tests.cpp',
  'src/shock_segment_search.hpp', 'src/shock_segment_search.cpp', 'tests/shock_segment_search_tests.cpp',
  'tests/dos_condensed_nozzle_cantera.py',
  'tests/dos_frozen_nozzle_cantera.py', 'tests/dos_frozen_condensed_cantera.py',
  'tests/dos_nozzle_area_cantera.py',
  'tests/dos_nozzle_local_cantera.py',
  'tests/dos_nozzle_low_pressure_cantera.py',
  'tests/dos_fuel_nozzle_cantera.py',
  'tests/dos_nozzle_kp_cantera.py',
  'src/shock_velocity.hpp', 'src/shock_velocity.cpp', 'tests/shock_velocity_tests.cpp',
  'tests/dos_shock_ws_cantera.py',
  'tests/nozzle_tests.cpp', 'tests/shock_tests.cpp', 'tests/dos_mode_parser_tests.cpp',
  'tests/dos_nozzle_shock_cantera.py',
  'tests/CMakeLists.txt', 'tests/atomic_source_test.py', 'tests/c1_baseline.inc', 'tests/catalog_gui.inc', 'tests/catalog_tests.cpp',
  'tests/core_tests.cpp', 'tests/dos_cli_test.py', 'tests/dos_diagnostics_tests.cpp', 'tests/dos_fuel_cantera.py', 'tests/dos_mx_cantera.py', 'tests/dos_mx_hp_cantera.py', 'tests/dos_mx_ps_cantera.py', 'tests/dos_mx_tv_cantera.py', 'tests/dos_mx_ion_cantera.py', 'tests/dos_tests.cpp', 'tests/mx_parser_tests.cpp', 'tests/ideal_equilibrium_tests.cpp', 'tests/ion_ideal_equilibrium_tests.cpp', 'tests/mx_resolver_tests.cpp', 'tests/mx_ps_tests.cpp', 'tests/mx_tv_tests.cpp',
  'tests/gui_diagnostics.hpp', 'tests/gui_diagnostics_tests.cpp', 'tests/gui_tests.cpp', 'tests/gui_isolated_ws_tests.cpp', 'tests/dos_cancel_test_hook.hpp',
  'tests/dos_uv_condensed_cantera.py', 'tests/dos_nosol_cantera.py', 'tests/dos_nosol_carbon_cantera.py',
  'tests/dos_tv_condensed_cantera.py',
  'tests/hp_tests.cpp', 'tests/uv_tests.cpp', 'tests/json_test.hpp', 'tests/ion_source_test.py', 'tests/nasa_expanded_tests.cpp', 'tests/nasa_alkali_cantera.py', 'tests/nasa_alkali_ho_cantera.py', 'tests/nasa_expanded_cantera.py', 'tests/nasa_c2h5_cantera.py', 'tests/nasa_nho_cantera.py', 'tests/nasa_chon_cantera.py', 'tests/nasa_ions_tests.cpp', 'tests/nasa_ions_hp_tests.cpp', 'tests/nasa_tv_tests.cpp', 'tests/nasa_uv_tests.cpp', 'tests/phase_grid_tests.cpp',
  'tests/nasa_kr_xe_cli.py',
  'tests/astra_air_cli.py',
  'tests/astra_salt_cli.py',
  'tests/astra_private_ions_cli.py',
  'tests/astra_private_fix_cli.py',
  'tests/astra_ion_overlay_cli.py',
  'src/local_astra_catalog.hpp', 'src/local_astra_catalog.cpp', 'src/astra_bas.hpp', 'src/astra_bas.cpp', 'tests/astra_bas_tests.cpp',
  'tests/astra_index_tests.cpp',
  'tests/nasa_noble_cantera.py', 'tests/relaxation_tests.cpp', 'tests/ps_tests.cpp', 'tests/vs_tests.cpp', 'tests/segment_search_tests.cpp', 'tests/segment_execute_tests.cpp', 'tests/segment_report_tests.cpp', 'tests/segment_dos_tests.cpp', 'tests/series_tests.cpp', 'tests/test_sandbox.hpp',
  'tests/test_sandbox_tests.cpp', 'tests/transport_source_test.py', 'tests/transport_tests.inc',
  'tests/tx_grid_capture.hpp', 'tests/tx_grid_gui.inc',
  'data/extract_nasa.py', 'data/extract_atomic_masses.py', 'data/transport-extract.py'
) + @(Get-Content -LiteralPath (Join-Path $PSScriptRoot 'portable-files.txt'))

$root = (Resolve-Path -LiteralPath (Split-Path -Parent $PSScriptRoot)).Path
$seen = [Collections.Generic.HashSet[string]]::new([StringComparer]::OrdinalIgnoreCase)
foreach ($relative in $files) {
  if (-not $seen.Add($relative)) { throw "Duplicate source file: $relative" }
  $path = Join-Path $root $relative
  if (-not (Test-Path -LiteralPath $path -PathType Leaf)) { throw "Required source file is missing: $relative" }
  # Never follow a link out of the selected source tree.
  $current = $root
  foreach ($part in ($relative -split '/')) {
    $current = Join-Path $current $part
    if ((Get-Item -LiteralPath $current -Force).Attributes -band [IO.FileAttributes]::ReparsePoint) {
      throw "Links are not accepted in the source export: $relative"
    }
  }
}
# Check local C++ dependencies against the reviewed list. Never add
# unlisted files to the archive automatically.
foreach ($relative in $files) {
  if ($relative -notmatch '^(src|tests)/[^/]+\.(cpp|hpp|inc)$') { continue }
  $folder = $Matches[1]
  $source = [IO.File]::ReadAllText((Join-Path $root $relative))
  foreach ($include in [regex]::Matches($source, '(?m)^\s*#\s*include\s+"([\w.-]+)"')) {
    $name = $include.Groups[1].Value
    if (-not $seen.Contains("$folder/$name") -and -not $seen.Contains("src/$name")) {
      throw "Source export is missing $name included by $relative"
    }
  }
}
$build = Join-Path $root 'build'
New-Item -ItemType Directory -Path $build -Force | Out-Null
$archive = Join-Path $build ('Ethermo-source-' + [guid]::NewGuid().ToString('N') + '.zip')
$temporary = $archive + '.partial'
$stream = [IO.File]::Open($temporary, [IO.FileMode]::CreateNew, [IO.FileAccess]::Write, [IO.FileShare]::None)
try {
  $zip = [IO.Compression.ZipArchive]::new($stream, [IO.Compression.ZipArchiveMode]::Create, $false)
  try {
    foreach ($relative in $files) {
      [IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, (Join-Path $root $relative), $relative) | Out-Null
    }
  } finally { $zip.Dispose() }
} finally { $stream.Dispose() }
[IO.File]::Move($temporary, $archive)
Write-Host "Source archive: $archive"
