using Documenter
using DocumenterCitations
using CertifiedHomotopyTracking

bib = CitationBibliography(joinpath(@__DIR__, "src", "refs.bib"), style=:alpha)
ci = get(ENV, "CI", "false") == "true"

makedocs(
    sitename = "CertifiedHomotopyTracking.jl",
    modules = [CertifiedHomotopyTracking],
    remotes = ispath(joinpath(@__DIR__, "..", ".git")) ? Dict() : nothing,
    plugins = [bib],
    format = Documenter.HTML(
        prettyurls = ci,
        edit_link = ci ? :commit : nothing,
    ),
    pages = [
        "Home" => "index.md",
        "Getting Started" => "getting-started.md",
        "Migrating from 1.x" => "migration.md",
        "Homotopies and Systems" => "homotopies-and-systems.md",
        "Algorithms" => "algorithms.md",
        "Tracking" => [
            "Path Tracking" => "tracking/path-tracking.md",
            "Tracking Results" => "tracking/results.md",
        ],
        "A Posteriori Path Certification" => [
            "A Posteriori Certification" => "posteriori/certification.md",
            "Numerical Trace" => "posteriori/low-level.md",
            "Certificates and Replay" => "posteriori/certificates.md",
            "Rational Circuits" => "posteriori/rational.md",
            "Projective Certification" => "posteriori/projective.md",
            "Visualizing Tubes" => "posteriori/visualization.md",
        ],
        "Monodromy" => [
            "Solving Monodromy" => "monodromy/solving.md",
            "Homotopy Graph" => "monodromy/graph.md",
            "Results" => "monodromy/results.md",
            "GAP Computations" => "monodromy/gap.md",
        ],
        "Variety Approximations" => "variety-approximations.md",
        "Visualization" => "visualization.md",
        "Examples Gallery" => "examples.md",
        "Troubleshooting" => "troubleshooting.md",
        "Low-level API" => [
            "Krawczyk Test" => "krawczyk-test.md",
            "Interval Arithmetic" => "intervals.md",
        ],
        "References" => "references.md",
    ],
    checkdocs = :none,
)

if get(ENV, "CHT_DEPLOY_DOCS", "false") == "true"
    deploydocs(
        repo = "github.com/klee669/CertifiedHomotopyTracking.jl.git",
        devbranch = "main",
    )
end
