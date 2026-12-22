using smearFEM
using Documenter

DocMeta.setdocmeta!(smearFEM, :DocTestSetup, :(using smearFEM); recursive=true)

makedocs(;
    modules=[smearFEM],
    authors="soshalaw <soshalaweerathunge@gmail.com> and contributors",
    sitename="smearFEM.jl",
    warnonly=[:missing_docs],
    format=Documenter.HTML(;
        canonical="https://soshalaw.github.io/smearFEM.jl",
        edit_link="develop",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
        "Examples" => "examples.md",
        "API Reference" => [
            "Models, scenarios and geometries" => "api/models_scenarios_and_geometries.md",
            "Meshes" => "api/meshes.md",
            "Stokes squeeze flow" => "api/stokes_squeeze_flow.md",
            "Rigid probes and grippers" => "api/rigid_probes_and_grippers.md",
            "Linear elasticity and volume update" => "api/linear_elasticity_and_volume_update.md",
            "Parameter estimation" => "api/parameter_estimation.md",
            "Volume fill for occlusions" => "api/volume_fill_for_occlusions.md",
            "Perception link" => "api/perception_link.md",
            "Input, output and plotting" => "api/input_output_and_plotting.md",
        ],
    ],
)

deploydocs(;
    repo="github.com/soshalaw/smearFEM.jl",
    devbranch="dev",
)
