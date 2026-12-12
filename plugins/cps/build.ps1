# Rebuild the archived solver without touching the current solver checkout.
param(
    [string]$SolverRoot = (Join-Path $PSScriptRoot '../../../sphandipc'),
    [string]$CpsRepo = (Join-Path $PSScriptRoot '../../../baselines/cps-xie23'),
    [int]$Jobs = 6
)
$ErrorActionPreference = 'Stop'
$rev = 'e9e4f94ea06682043487a47547cd84483034333b'
$archive = [IO.Path]::GetFullPath($CpsRepo)
$src = (Resolve-Path -LiteralPath $SolverRoot).Path.Replace('\','/')
$patch = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot 'trace.patch')).Path
$bin = "$src/.tools/w64devkit/bin"
$oldPath, $oldNvrtc = $env:PATH, $env:SPHIPC_NVRTC
function Invoke-CpsBuildCommand {
    param([string]$Program, [string[]]$Arguments)
    & $Program @Arguments
    if ($LASTEXITCODE) { throw "$Program failed with exit code $LASTEXITCODE" }
}
if (!(Test-Path -LiteralPath $archive)) {
    Invoke-CpsBuildCommand git @('clone','--local','--no-checkout',$src,$archive)
    Invoke-CpsBuildCommand git @('-C',$archive,'checkout','--detach',$rev)
}
if (!(Test-Path -LiteralPath "$archive/.git") -or (git -C $archive rev-parse HEAD) -ne $rev) {
    throw "Choose a new directory or a dedicated detached clone at $rev with -CpsRepo."
}
if (!(git -C $archive status --porcelain)) {
    Invoke-CpsBuildCommand git @('-C',$archive,'apply',$patch)
}
$files = @(git -C $archive status --porcelain)
$hash = (Get-FileHash -LiteralPath "$archive/benchmarks/cpu_adapter.cpp" -Algorithm SHA256).Hash
if ($files.Count -ne 1 -or $files[0] -ne ' M benchmarks/cpu_adapter.cpp' -or
    $hash -ne '40a86454fde676a9fec88743bcf9d94d20fabcd5cae2b82cacd00e42137ff922') {
    throw "Unexpected CPS source changes. Use an empty destination with -CpsRepo."
}
try {
    $env:PATH = "$bin;$oldPath"
    $env:SPHIPC_NVRTC = "$src/.tools/cuda-12.2/bin/nvrtc64_120_0.dll"
    $options = @('-S',$archive,'-B',"$archive/build",'-G','Ninja','-DCMAKE_BUILD_TYPE=Release',
        '-DSPHIPC_BUILD_NEXT=ON',"-DCMAKE_CXX_COMPILER=$bin/g++.exe","-DCMAKE_C_COMPILER=$bin/gcc.exe",
        "-DCMAKE_MAKE_PROGRAM=$bin/ninja.exe","-DCPM_SOURCE_CACHE=$src/.tools/CPM",
        "-DSPHIPC_CUDA_PACKAGES=$src/.tools/next-cudss/nvidia",
        "-DPython3_EXECUTABLE=$src/.tools/bench-env/tools/python.exe",
        "-DFETCHCONTENT_SOURCE_DIR_SPHIPC_EIGEN_HEADERS=$src/external/eigen",
        "-DFETCHCONTENT_SOURCE_DIR_IPCTK=$src/external/ipc-toolkit")
    Invoke-CpsBuildCommand "$bin/cmake.exe" $options
    Invoke-CpsBuildCommand "$bin/cmake.exe" @('--build',"$archive/build",'--parallel',"$Jobs",'--target',
        'sphipc_tests','sphipc_run','sphipc_next','sphipc_next_host','sphipc_next_run','sphipc_next_schur_check',
        'sphipc_next_contact_check','sphipc_next_cuda_check','sphipc_next_neighborhood_check')
    Invoke-CpsBuildCommand "$bin/ctest.exe" @('--test-dir',"$archive/build",'--output-on-failure')
} finally {
    $env:PATH = $oldPath
    $env:SPHIPC_NVRTC = $oldNvrtc
}
