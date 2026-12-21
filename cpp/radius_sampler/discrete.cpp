#include "discrete.h"


// ================================================================
// Discrete
// ================================================================

Discrete::Discrete(std::vector<double> _radii, std::vector<double> weights, bool preserve_species) : preserve_species(preserve_species), radii(std::move(_radii)) {
    number_of_bins_ = radii.size();
    if (radii.empty())
        throw std::invalid_argument("radii must not be empty.");

    if (weights.size() != radii.size())
        throw std::invalid_argument("weights must match radii size.");

    for (double r : radii) {
        if (!std::isfinite(r) || r <= 0.0)
            throw std::invalid_argument("radii must be positive.");

        maximum_radius = std::max(maximum_radius, r);
    }

    if (preserve_species) {
        auto sorted = radii;
        std::sort(sorted.begin(), sorted.end());

        if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
            throw std::invalid_argument("Discrete species require distinct radii.");
    }

    double weight_sum = 0.0;
    for (double w : weights) {
        if (!std::isfinite(w) || w < 0.0)
            throw std::invalid_argument("weights must be >= 0.");
        weight_sum += w;
    }

    if (!std::isfinite(weight_sum) || weight_sum <= 0.0)
        throw std::invalid_argument("weights must sum to a positive value.");

    // NEW: store normalized weights for to_bins()
    weights_ = std::move(weights);
    for (double& w : weights_) {
        w /= weight_sum;
    }

    // Build CDF from normalized weights_
    cumulative_probability.resize(weights_.size());
    double cumulative = 0.0;

    for (std::size_t i = 0; i < weights_.size(); ++i) {
        cumulative += weights_[i];
        cumulative_probability[i] = cumulative;
    }

    cumulative_probability.back() = 1.0;

    this->set_number_of_bins(this->number_of_bins_);

    if (number_of_bins_ > 0) {
        bin_edges_.resize(number_of_bins_ + 1);

        const double min_r = *std::min_element(radii.begin(), radii.end());
        const double max_r = maximum_radius;

        const double dr = (max_r - min_r) / static_cast<double>(number_of_bins_);

        for (std::size_t i = 0; i <= number_of_bins_; ++i)
            bin_edges_[i] = min_r + dr * static_cast<double>(i);
    }
    this->validate_bin_edges();
}

double Discrete::sample_radius(std::mt19937_64& random_generator)
{
    std::uniform_real_distribution<double> uniform_01(0.0, 1.0);
    const double u = uniform_01(random_generator);

    auto it = std::lower_bound(cumulative_probability.begin(), cumulative_probability.end(), u);

    std::size_t index = std::distance(cumulative_probability.begin(), it);
    if (index >= radii.size())
        index = radii.size() - 1;

    return radii[index];
}

int Discrete::bin_index(double r) const {
    if (number_of_bins_ == 0)
        return -1;

    if (preserve_species) {
        const auto species = std::find(radii.begin(), radii.end(), r);

        if (species == radii.end())
            throw std::invalid_argument("Radius outside the discrete mixture.");

        return static_cast<int>(std::distance(radii.begin(), species));
    }

    auto it = std::upper_bound(bin_edges_.begin(), bin_edges_.end(), r);
    int idx = static_cast<int>(std::distance(bin_edges_.begin(), it)) - 1;

    if (idx < 0)
        idx = 0;
    if (idx >= static_cast<int>(number_of_bins_))
        idx = static_cast<int>(number_of_bins_ - 1);

    return idx;
}

std::pair<std::vector<double>, std::vector<double>>
Discrete::to_bins() const
{
    if (radii.empty()) {
        throw std::runtime_error("Discrete::to_bins: radii is empty.");
    }
    if (weights_.size() != radii.size()) {
        throw std::runtime_error("Discrete::to_bins: weights and radii size mismatch.");
    }
    return {radii, weights_};
}

std::pair<std::vector<double>, std::vector<double>> Discrete::proposal_bins() const {
    if (bin_edges_.empty())
        return {};

    return to_bins();
}
