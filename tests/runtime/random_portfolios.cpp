// Random models: every way to project a person gives the same numbers.
//
// The generic solver has five fast paths: SIMD lanes over individuals for Markov
// models, two scans over time for a few people on several threads, cohort sweeps
// for models with time in state that nobody re-enters, and convolutions for
// hazards that do not depend on time. The number of steps, individuals and
// threads, the hazards and the outputs decide which one runs.
//
// None of them can return the whole distribution of time in state. A projection
// of one person that asks for it therefore goes step by step and cell by cell,
// and is the reference here. The reference must also keep a total probability of
// one.
//
//   smflow_random_portfolios [models] [first seed]
//
// A failure prints the seed; run `1 <seed>` to repeat it.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "smflow/solve.h"

namespace {

namespace model = smflow::model;
using model::Function;

constexpr double kTolerance = 1e-12;

// On both sides of 4 and 8 lanes, with and without people left over.
constexpr int kPortfolioSizes[] = {1, 2, 3, 4, 5, 7, 8, 9, 13, 19};

// The fast paths start at 64, 192, 256 and 1024 steps. Multiples of 16, so that
// every horizon and number of records below divides them.
constexpr int kSteps[] = {16, 48, 96, 256, 1040};

// Where the transitions go: all from the first state, from the first state through
// one other state to the last, only to later states, or anywhere.
enum class Shape { star, disability, acyclic, cyclic };

// What the hazards may depend on, besides the individual.
enum class Clock { time, duration, both };

struct Hazard {
  model::Transition transition;
  unsigned axes = 0;
  double level = 0;
  double slope = 0;
};

struct RandomModel {
  std::vector<std::string> states;
  std::vector<Hazard> hazards;
  std::vector<int> start;  // indices of the states where people can start
  Shape shape = Shape::star;
  Clock clock = Clock::time;
  int horizon = 1;
  int steps = 1;
  int records = 1;
  smflow::plan::Output probability = smflow::plan::OUTPUT_STATE;
  std::vector<double> covariate;  // one for each person
};

class Random {
 public:
  explicit Random(unsigned seed) : engine_(seed) {}
  int below(int n) {
    return static_cast<int>(engine_() % static_cast<unsigned>(n));
  }
  template <class T, std::size_t N>
  T pick(const T (&values)[N]) {
    return values[below(static_cast<int>(N))];
  }
  double uniform() {
    return engine_() / 4294967296.0;
  }

 private:
  std::mt19937 engine_;  // its sequence is the same on every platform
};

bool allowed(Shape shape, int states, int from, int to) {
  switch (shape) {
    case Shape::star:
      return from == 0 && to != 0;
    case Shape::disability:
      return from < to && (from == 0 || to == states - 1);
    case Shape::acyclic:
      return from < to;
    default:
      return from != to;
  }
}

// Whether a state may be out of reach without this transition.
bool needed(Shape shape, int states, int from, int to) {
  if (shape == Shape::star)
    return from == 0;
  if (shape == Shape::disability)
    return from != 0 || to < states - 1 || states == 2;
  return to == from + 1;
}

RandomModel make_model(unsigned seed) {
  Random random(seed);
  RandomModel m;
  const int states = 2 + random.below(4);
  for (int s = 0; s < states; ++s)
    m.states.push_back("s" + std::to_string(s));
  m.shape = random.pick({Shape::star, Shape::disability, Shape::acyclic, Shape::cyclic});
  m.clock = random.pick({Clock::time, Clock::duration, Clock::both});
  for (int from = 0; from < states; ++from) {
    for (int to = 0; to < states; ++to) {
      if (!allowed(m.shape, states, from, to) ||
          (!needed(m.shape, states, from, to) && random.below(2) == 0)) {
        continue;
      }
      Hazard hazard;
      hazard.transition = {m.states[from], m.states[to]};
      hazard.axes = static_cast<unsigned>(random.below(8));
      if (m.clock == Clock::time)
        hazard.axes &= ~static_cast<unsigned>(Function::duration);
      if (m.clock == Clock::duration)
        hazard.axes &= ~static_cast<unsigned>(Function::time);
      hazard.level = random.below(8) == 0 ? 0.0 : 0.02 + 0.6 * random.uniform();
      hazard.slope = random.uniform() - 0.5;
      m.hazards.push_back(hazard);
    }
  }
  m.start.push_back(0);
  if ((m.shape == Shape::acyclic || m.shape == Shape::cyclic) && random.below(2) == 0)
    m.start.push_back(1);
  m.horizon = random.pick({2, 4, 8});
  m.steps = random.pick(kSteps);
  m.records = random.pick({2, 4, 8, 16});
  m.probability = random.pick({smflow::plan::OUTPUT_STATE, smflow::plan::OUTPUT_COMPONENTS});
  const int people = random.pick(kPortfolioSizes);
  for (int person = 0; person < people; ++person)
    m.covariate.push_back(random.uniform());
  return m;
}

// Projects `count` people from `first`.
model::Result project(const RandomModel& m, smflow::plan::Output probability, int first, int count,
                      int threads) {
  const double* x = m.covariate.data() + first;
  const auto person = [x](int i) { return x[i]; };
  std::map<model::Transition, Function> intensities;
  for (const Hazard& h : m.hazards) {
    if (h.axes == 0) {
      intensities.emplace(h.transition, h.level);
      continue;
    }
    intensities.emplace(h.transition, Function(
                                          [h, person](double t, double d, int i) {
                                            double score = 0;
                                            if ((h.axes & Function::time) != 0)
                                              score += 0.2 * t;
                                            if ((h.axes & Function::duration) != 0)
                                              score -= d;
                                            if ((h.axes & Function::individual) != 0)
                                              score += person(i);
                                            return h.level * std::exp(h.slope * score);
                                          },
                                          h.axes));
  }
  std::vector<model::Transition> transitions;
  for (const Hazard& h : m.hazards)
    transitions.push_back(h.transition);

  // Everybody has an event at a time of their own.
  std::vector<double> event;
  for (int i = 0; i < count; ++i)
    event.push_back(std::floor(person(i) * m.steps) * m.horizon / m.steps);
  model::Cashflows cashflows;
  cashflows.components = {
      {"rate",
       model::STATE_RATE,
       {{m.states[0],
         Function([person](double t, double, int i) { return 1 + person(i) + 0.1 * t; },
                  Function::time | Function::individual),
         {},
         "",
         1.0}}},
      {"lump", model::TRANSITION_LUMP, {{m.hazards[0].transition, 2.5, {}, "", 1.0}}},
      {"event", model::SCHEDULED_EVENT, {{m.states[0], 40.0, event, "", 1.0}}}};

  model::SolveRequest request;
  for (const int s : m.start) {
    model::InitialState state;
    state.state = m.states[static_cast<std::size_t>(s)];
    state.mass = {1.0 / static_cast<double>(m.start.size())};
    request.initial.push_back(state);
  }
  request.grid.horizon = m.horizon;
  request.grid.steps_per_unit = m.steps / m.horizon;
  request.grid.record_every = m.steps / m.records;
  request.individuals = count;
  request.outputs = {
      model::ProbabilityOutput{"probability", probability}, model::present_value("value", 0.03),
      model::CashflowOutput{"payments", model::VIEW_GROUP, {"rate", "lump", "event"}}};
  return model::solve(model::Model(m.states, transitions, intensities), request, cashflows,
                      model::Execution(threads));
}

// The probability of each time and state for one person. The arrays of a
// probability output start with the axes time, individual and state. They are
// parts of it: the density, over the durations if there is a fourth axis, and the
// mass that has been in the state since the start.
std::vector<double> occupancy(const model::Result& result, int person) {
  std::vector<double> sums;
  for (const auto& array : result.at("probability").arrays) {
    const std::size_t times = static_cast<std::size_t>(array.dimensions.at(0));
    const std::size_t people = static_cast<std::size_t>(array.dimensions.at(1));
    const std::size_t states = static_cast<std::size_t>(array.dimensions.at(2));
    sums.resize(times * states, 0.0);
    for (std::size_t k = 0; k < array.values.size(); ++k) {
      if (k / times % people == static_cast<std::size_t>(person))
        sums.at(k % times + k / (times * people) % states * times) += array.values[k];
    }
  }
  return sums;
}

// The present value and the payments of each interval for one person. The
// individual is the last axis of these arrays.
std::vector<double> payments(const model::Result& result, int person) {
  std::vector<double> values;
  for (const char* name : {"value", "payments"}) {
    for (const auto& array : result.at(name).arrays) {
      const std::size_t size =
          array.values.size() / static_cast<std::size_t>(array.dimensions.back());
      const auto first = array.values.begin() + static_cast<std::ptrdiff_t>(size) * person;
      values.insert(values.end(), first, first + static_cast<std::ptrdiff_t>(size));
    }
  }
  return values;
}

// The largest difference, relative for values above one. Infinite for NaN and
// for another number of values.
double largest_gap(const std::vector<double>& got, const std::vector<double>& want) {
  if (got.size() != want.size() || want.empty())
    return HUGE_VAL;
  double worst = 0;
  for (std::size_t k = 0; k < want.size(); ++k) {
    const double gap = std::fabs(got[k] - want[k]) / std::fmax(1.0, std::fabs(want[k]));
    worst = std::isnan(gap) ? HUGE_VAL : std::fmax(worst, gap);
  }
  return worst;
}

bool check_model(unsigned seed) {
  const RandomModel m = make_model(seed);
  const int people = static_cast<int>(m.covariate.size());
  const model::Result together = project(m, m.probability, 0, people, 1);
  const model::Result threaded = project(m, m.probability, 0, people, 3);
  bool ok = true;
  for (int person = 0; person < people && ok; ++person) {
    const model::Result reference = project(m, smflow::plan::OUTPUT_FULL, person, 1, 1);
    const std::vector<double> probability = occupancy(reference, 0);
    const std::vector<double> paid = payments(reference, 0);
    const auto check = [&](const char* what, double error) {
      if (error <= kTolerance)
        return;
      std::fprintf(stderr, "FAIL seed %u, %d steps, %zu states, person %d of %d, %s: %.3e\n", seed,
                   m.steps, m.states.size(), person + 1, people, what, error);
      ok = false;
    };
    const std::size_t times = reference.times.size();
    std::vector<double> total(times, 0.0);
    for (std::size_t k = 0; k < probability.size(); ++k)
      total[k % times] += probability[k];
    check("total probability", largest_gap(total, std::vector<double>(times, 1.0)));

    const auto compare = [&](const char* what, const model::Result& result, int index) {
      check(what, std::fmax(largest_gap(occupancy(result, index), probability),
                            largest_gap(payments(result, index), paid)));
    };
    compare("together on 1 thread", together, person);
    compare("together on 3 threads", threaded, person);
    compare("alone on 1 thread", project(m, m.probability, person, 1, 1), 0);
    compare("alone on 3 threads", project(m, m.probability, person, 1, 3), 0);
  }
  return ok;
}

}  // namespace

int main(int argc, char** argv) {
  const int models = argc > 1 ? std::atoi(argv[1]) : 60;
  const unsigned first = argc > 2 ? static_cast<unsigned>(std::strtoul(argv[2], nullptr, 10)) : 1;
  int failed = 0;
  for (int i = 0; i < models; ++i) {
    const unsigned seed = first + static_cast<unsigned>(i);
    try {
      failed += !check_model(seed);
    } catch (const std::exception& error) {
      std::fprintf(stderr, "FAIL seed %u: %s\n", seed, error.what());
      ++failed;
    }
  }
  std::printf("%d random models, %d failed\n", models, failed);
  return failed == 0 ? 0 : 1;
}
