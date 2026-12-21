#include "metropolis.h"

#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>

#include <pint/pint.h>

namespace py = pybind11;

namespace {

void set_maximum_displacement(MetropolisOptions& options, const py::object& value) {
    const double displacement = to_meters_strict(value);

    if (!(displacement > 0.0) || !std::isfinite(displacement)) {
        throw std::invalid_argument("maximum_displacement must be finite and positive.");
    }

    options.maximum_displacement = displacement;
}

py::object run_and_wrap(MetropolisSimulator &simulator, bool independent) {
    auto cpp_result = [&]() {
        if (independent) {
            py::gil_scoped_release release;
            return simulator.run();
        }

        return simulator.run();
    }();
    py::object result_class = py::module_::import("PackLab.monte_carlo.results").attr("PackingResult");
    py::dict metadata;
    metadata["random_seed"] = simulator.get_options()->random_seed;
    metadata["number_of_sweeps"] = simulator.get_options()->number_of_sweeps;
    metadata["maximum_displacement_m"] = simulator.get_options()->maximum_displacement;
    return result_class(
        py::arg("binding") = py::cast(std::move(cpp_result)),
        py::arg("source") = "metropolis",
        py::arg("run_metadata") = metadata
    );
}

py::object run_sweeps_and_wrap(MetropolisSimulator& simulator, std::size_t number_of_sweeps) {
    auto cpp_result = simulator.run_sweeps(number_of_sweeps);
    py::object result_class = py::module_::import("PackLab.monte_carlo.results").attr("PackingResult");
    py::dict metadata;
    metadata["random_seed"] = simulator.get_options()->random_seed;
    metadata["number_of_sweeps"] = number_of_sweeps;
    metadata["maximum_displacement_m"] = simulator.get_options()->maximum_displacement;
    return result_class(
        py::arg("binding") = py::cast(std::move(cpp_result)),
        py::arg("source") = "metropolis",
        py::arg("run_metadata") = metadata
    );
}

}  // namespace

PYBIND11_MODULE(metropolis, module) {
    module.doc() = "Equilibrium Metropolis sampling for hard-sphere configurations.";

    py::class_<MetropolisOptions, std::shared_ptr<MetropolisOptions>>(module, "MetropolisOptions", R"doc(
Numerical settings for fixed-volume hard-sphere Metropolis sampling.

The maximum displacement is the maximum absolute displacement proposed along
each coordinate in one move.  Tune it to obtain a practical acceptance rate.
)doc")
        .def(
            py::init([](std::uint64_t random_seed, std::size_t number_of_sweeps, const py::object& maximum_displacement) {
                MetropolisOptions options;
                options.random_seed = random_seed;
                options.number_of_sweeps = number_of_sweeps;

                if (!maximum_displacement.is_none()) {
                    set_maximum_displacement(options, maximum_displacement);
                }

                return options;
            }),
            py::kw_only(),
            py::arg("random_seed") = MetropolisOptions{}.random_seed,
            py::arg("number_of_sweeps") = MetropolisOptions{}.number_of_sweeps,
            py::arg("maximum_displacement") = py::none(),
            "Configure the seed, sweep count, and optional length-valued displacement."
        )
        .def_readwrite("random_seed", &MetropolisOptions::random_seed)
        .def_readwrite("number_of_sweeps", &MetropolisOptions::number_of_sweeps)
        .def_property(
            "maximum_displacement",
            [](const MetropolisOptions& options) {
                return meters_quantity_with_ureg(get_shared_ureg(), options.maximum_displacement);
            },
            &set_maximum_displacement,
            "pint.Quantity: Maximum absolute displacement along each coordinate."
        )
        .def("__repr__", [](const MetropolisOptions& options) {
            return "<MetropolisOptions sweeps=" + std::to_string(options.number_of_sweeps) + ">";
        });

    py::class_<MetropolisStatistics>(module, "MetropolisStatistics", R"doc(
Move statistics from an equilibrium hard-sphere Metropolis simulation.

Unlike :class:`PackingStatistics`, these counters describe displacement moves,
not RSA insertion attempts.
)doc")
        .def_readonly("attempted_moves", &MetropolisStatistics::attempted_moves)
        .def_readonly("accepted_moves", &MetropolisStatistics::accepted_moves)
        .def_readonly("rejected_moves", &MetropolisStatistics::rejected_moves)
        .def_readonly("completed_sweeps", &MetropolisStatistics::completed_sweeps)
        .def_readonly("total_runtime_seconds", &MetropolisStatistics::total_runtime_seconds)
        .def_property_readonly("acceptance_rate", &MetropolisStatistics::acceptance_rate);

    py::class_<MetropolisSimulator>(module, "MetropolisSimulator", R"doc(
Equilibrate a non-overlapping hard-sphere configuration using Metropolis moves.

Parameters
----------
domain : PackingDomain
    Fixed simulation domain and boundary conditions.
initial_configuration : PackingConfiguration
    Valid, non-overlapping configuration, for example from ``RSASimulator``.
options : MetropolisOptions
    Sweep count, proposal displacement, and seed.

Notes
-----
This sampler holds particle count, radii, and class labels fixed. It is an
equilibrium workflow and is not a continuation of RSA deposition.
)doc")
        .def_property_readonly("options", &MetropolisSimulator::get_options, "Current proposal and sweep controls.")
        .def(
            "_realization",
            [](const MetropolisSimulator &self, std::uint64_t seed) {
                auto options = std::make_shared<MetropolisOptions>(*self.get_options());
                options->random_seed = seed;
                MetropolisSimulator replica(std::make_shared<MCDomain>(*self.domain), self.sphere_configuration, options);
                return run_and_wrap(replica, true);
            },
            "Run a seeded independent replica without advancing this simulator."
        )
        .def(py::init<std::shared_ptr<MCDomain>, std::shared_ptr<SphereConfiguration>, std::shared_ptr<MetropolisOptions>>(), py::arg("domain"), py::arg("initial_configuration"), py::arg("options"))
        .def_static(
            "from_packing",
            [](const py::object &packing, std::shared_ptr<MetropolisOptions> options) {
                const auto result_type = py::module_::import("PackLab.monte_carlo.results").attr("PackingResult");

                if (!py::isinstance(packing, result_type))
                    throw py::type_error("packing must be a PackingResult.");

                return std::make_unique<MetropolisSimulator>(packing.attr("domain").cast<std::shared_ptr<MCDomain>>(), packing.attr("sphere_configuration").cast<std::shared_ptr<SphereConfiguration>>(), std::move(options));
            },
            py::kw_only(),
            py::arg("packing"),
            py::arg("options"),
            R"doc(
Initialize Metropolis using a packing result and its stored domain.

Parameters
----------
packing : PackingResult
    Starting sphere configuration, box dimensions, and boundary conditions.
options : MetropolisOptions
    Sweep count, proposal displacement, and seed.

Returns
-------
MetropolisSimulator
    An independent simulator initialized from the packing snapshot.
)doc"
        )
        .def("reset", &MetropolisSimulator::reset, "Restore the supplied initial configuration.")
        .def(
            "run",
            [](MetropolisSimulator &self) { return run_and_wrap(self, false); },
            "Run all configured sweeps and return a PackingResult."
        )
        .def("run_sweeps", &run_sweeps_and_wrap, py::arg("number_of_sweeps"), "Run a positive or zero explicit number of sweeps without resetting.")
        .def_readonly("domain", &MetropolisSimulator::domain, py::return_value_policy::reference_internal, "Fixed simulation domain.")
        .def_readonly("sphere_configuration", &MetropolisSimulator::sphere_configuration, py::return_value_policy::reference_internal, "Current configuration after accepted displacement moves.")
        .def_property_readonly(
            "cumulative_displacements",
            [](const MetropolisSimulator &simulator) {
                py::array_t<double> values({static_cast<py::ssize_t>(simulator.cumulative_displacements.size()), py::ssize_t(3)});
                auto output = values.mutable_unchecked<2>();
                for (py::ssize_t index = 0; index < output.shape(0); ++index) {
                    const auto &value = simulator.cumulative_displacements[static_cast<std::size_t>(index)];
                    output(index, 0) = value.x;
                    output(index, 1) = value.y;
                    output(index, 2) = value.z;
                }
                return py::reinterpret_borrow<py::object>(values) * get_shared_ureg().attr("meter");
            },
            "Accepted displacement since reset as a quantity of shape (N, 3), including periodic crossings. Returns a copy."
        )
        .def_readonly("statistics", &MetropolisSimulator::statistics, py::return_value_policy::reference_internal, "Metropolis displacement-move statistics.")
        .def("__repr__", [](const MetropolisSimulator &) { return "<MetropolisSimulator>"; });
}
