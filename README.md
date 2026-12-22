# QuadWild with Bi-MDF solver

This repo is a fork of [nicopietroni/quadwild](https://github.com/nicopietroni/quadwild). The original readme is preserved as [README_orig.md](README_orig.md)

Its main purpose is to demonstrate the use of Bi-MDF quantization, see our [Project page](https://www.algohex.eu/publications/bimdf-quantization).

The main code for Bi-MDF modeling can be found in [libs/quadretopology/quadretopology/qr_flow.cpp](libs/quadretopology/quadretopology/qr_flow.cpp)

## Changes in this fork (troberstones/quadwild-bimdf, branch `mindini`, from December 2026)

Made for the Quad Remesh node of Mindini, on top of cgg-bern/quadwild-bimdf @36f5a94:

- The automatic remesh edge length no longer goes to zero on open or very thin meshes, which used up all memory.
- `target_quads` in the main config asks for a number of quads.
- `quad_from_patches` reads an optional `<mesh>.density` file (the number of vertices, then a number above 0 for each): quad edges are that many times closer there. `target_quads` still sets the total.
- `curvature_radius` in the prep config has the direction field follow the broad shape: the curvature within that distance (and 1.8 times it), however fine the mesh, instead of over three rings of its triangles.
- `follow_field` in the main config turns the quads towards the direction field after the smoothing. The patches' quad counts slant the rows, and spacing the quads evenly keeps the slant.
- Features given in a `.sharp` file no longer gain stray edges while remeshing: edges that do not lie along a given feature lose their mark.
- Smoothing slides points along borders and features so that rows of quads cross them squarely, instead of meeting them at the slant the quantization left.

## Changes from original QuadWild

- Add Bi-MDF solver for quantization that can be used instead of Gurobi IQPs
- Changed to CMake build system
- Fixed alignment bug
- Changed commandline arguments
- Extended config file format
- Build without Gurobi -- controlled by CMake variable `QUADRETOPOLOGY_WITH_GUROBI`

## Pre-built binaries

We provide pre-built binaries in the [Releases section](https://github.com/cgg-bern/quadwild-bimdf/releases) for Linux, Windows and MacOS (arm64+x86_64).

## Building (classic)

You will need a relatively recent C++ compiler and CMake.
On MacOS, you can get them from [Homebrew](https://brew.sh/) using `brew install git cmake`.
This will also automatically install the required *XCode Command Line Tools*.

```
git clone --recursive https://github.com/cgg-bern/quadwild-bimdf/
cd quadwild-bimdf
cmake . -B build -DSATSUMA_ENABLE_BLOSSOM5=0
cmake --build build
```


## Usage

```
./build/Build/bin/quadwild path/to/input/mesh.obj  2 config/prep_config/basic_setup.txt
./build/Build/bin/quad_from_patches path/to/input/mesh_rem_p0.obj 123 config/main_config/flow_noalign_lemon.txt
```

Note that you need to add `_rem_p0.obj` to the filename of the input mesh; this is
the output from the main quadwild binary.

We included sample config files in `config/`. To improve output quality, adjust them to your needs :)

A `prep_config` file may end with one more line, `remesh_edge_length <length>`: the edge length the remesh
(`do_remesh 1`) aims at, in the units of the mesh. By default (0) it is chosen from the mesh's area and shape, for at
least 10,000 triangles whatever the size of the quads; set it to about the quad size when the quads are much smaller
than that, so that they follow the surface rather than the remesh's facets. A finer remesh takes longer: the
remesh, the field and the tracing grow with the number of triangles.

After it may come `curvature_radius <length>`: how far around each point to gather the curvature that the direction
field follows, in the units of the mesh. 3 to 4 times the size of the quads works well. By default (0) it is three rings
of triangles, which is less and less of the shape as the remesh gets finer.


A `main_config` file may end with one more line, `target_quads <count>`: how many quads to aim for, instead of
`scaleFact`. The size of the quads is corrected until the count is close; the patch layout sets the fewest possible.

After it may come `follow_field <weight>`, 0 (the default) to 1: how much a last smoothing step turns the quads towards
the direction field, against spacing them evenly; 0.7 works well. It needs the files `quadwild` wrote beside the mesh
(`_rem.obj`, `_rem.rosy`, `_rem.sharp`). Vertices stay on the surface, those of borders and features on their lines, and
connections do not change.


## Container-based building and usage with podman

The Dockerfile will most likely also work using Docker, but we didn't test this.

### MacOS specific note
You can install podman using [Homebrew](https://brew.sh/) with `brew install podman`.

On MacOS, all podman containers live in a Linux VM. If you don't have one yet, create one using
```
podman machine init
```

For a successful build, more memory than the default is requried, and more CPU cores speed it up:

```
podman machine stop # only required if running
podman machine set --memory 8192 podman-machine-default
podman machine set --cpus 4 podman-machine-default
podman machine start
```

### Building

Create the container:
```
podman build . --build-arg WITH_GUROBI=0 -t quadwild-bimdf
```

### Running
Run the binaries; you need to mount some volume into the container to access your data, for example mapping `/Users`:
```
podman run --rm  --volume /Users:/Users quadwild-bimdf quadwild arguments-as-described-above
podman run --rm  --volume /Users:/Users quadwild-bimdf quad_from_patches arguments-as-described-above
```



## License

QuadWild as well as our additions and changes are licensed under the [GPL3](LICENSE).


## Acknowledgements

This project has been developed as part of the [AlgoHex](https://www.algohex.eu/) project, which has received funding from the European Research Council (ERC) under the European Union’s Horizon 2020 research and innovation programme ([Grant agreement No. 853343](https://cordis.europa.eu/project/id/853343)).

