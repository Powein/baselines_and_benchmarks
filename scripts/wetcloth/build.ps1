# Build the native libWetCloth console solver and read-only observer, outside bench.
param(
    [string]$Root = (Join-Path $PSScriptRoot '../../../baselines'),
    [string]$CMake = (Join-Path $PSScriptRoot '../../../sphandipc/.tools/w64devkit/bin/cmake.exe'),
    [string]$TbbSource = (Join-Path $PSScriptRoot '../../../sphandipc/.tools/CPM/onetbb/820136c269eb2082624286116181ed3abf743ac8'),
    [int]$Jobs = 12
)
$ErrorActionPreference = 'Stop'
$Root = [IO.Path]::GetFullPath($Root)
if (!(Test-Path -LiteralPath $CMake)) { $CMake = 'cmake' }
if (!(Test-Path -LiteralPath $TbbSource)) { $TbbSource = "$Root/wetcloth-tbb" }

function Get-PinnedWetClothSource([string]$Path, [string]$Url, [string]$Revision) {
    if (!(Test-Path -LiteralPath $Path)) {
        & git clone --no-checkout --filter=blob:none $Url $Path
        if ($LASTEXITCODE) { throw "Clone failed for $Url" }
        & git -C $Path checkout --detach $Revision
        if ($LASTEXITCODE) { throw "Cannot check out $Revision" }
    }
    if ((git -C $Path rev-parse HEAD) -ne $Revision -or (git -C $Path status --porcelain)) {
        throw "Expected clean checkout of $Revision in $Path"
    }
    return (Resolve-Path -LiteralPath $Path).Path.Replace('\','/')
}

$src = Get-PinnedWetClothSource "$Root/wetcloth" 'https://github.com/raymondyfei/libwetcloth.git' 'b43993d775a0f9e3a9e32611f26936f2528fac37'
$tbb = Get-PinnedWetClothSource $TbbSource 'https://github.com/oneapi-src/oneTBB.git' 'a00cc3b8b5fb4d8115e9de56bf713157073ed68c'
$build = "$Root/wetcloth-build"
& $CMake -S $PSScriptRoot -B $build -G 'Visual Studio 17 2022' -A x64 '-DCMAKE_POLICY_VERSION_MINIMUM=3.5' "-DWETCLOTH_SOURCE=$src" "-DTBB_SOURCE=$tbb"
if ($LASTEXITCODE) { throw 'CMake configure failed' }
$previousCL = $env:CL
try {
    $env:CL = "/MP$Jobs"
    & $CMake --build $build --target wetcloth_trace --config Release --parallel $Jobs
    if ($LASTEXITCODE) { throw 'Compilation failed' }
} finally {
    $env:CL = $previousCL
}
