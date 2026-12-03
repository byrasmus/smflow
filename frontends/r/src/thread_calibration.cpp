// Convert R keys and persisted choices for the shared CPU/GPU calibration.

#include "../inst/include/smflow/runtime/thread_calibration.h"

#include <Rcpp.h>

#include <memory>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "../inst/include/smflow/runtime/calibration_store.h"
#include "owned_external_pointer.h"

namespace {

using Calibration = smflow::threading::GroupThreadCalibrations;

SEXP thread_calibration_tag() {
  return Rf_install("smflow_thread_calibration");
}

Calibration& thread_calibration(SEXP handle) {
  if (TYPEOF(handle) != EXTPTRSXP || R_ExternalPtrTag(handle) != thread_calibration_tag() ||
      R_ExternalPtrAddr(handle) == nullptr) {
    Rcpp::stop("internal: thread calibration handle is not valid");
  }
  return *static_cast<Calibration*>(R_ExternalPtrAddr(handle));
}

std::string_view thread_key_view(SEXP key) {
  if (TYPEOF(key) != STRSXP || Rf_xlength(key) != 1 || STRING_ELT(key, 0) == NA_STRING) {
    Rcpp::stop("internal: thread calibration key is not valid");
  }
  SEXP value = STRING_ELT(key, 0);
  return std::string_view(CHAR(value));
}

}  // namespace

// [[Rcpp::export(.sm_thread_session, rng = false)]]
SEXP sm_thread_session() {
  return smflow_r::owned_external_pointer(std::make_unique<Calibration>(),
                                          thread_calibration_tag());
}

// [[Rcpp::export(.sm_thread_choice, rng = false)]]
int sm_thread_choice(SEXP handle, SEXP key) {
  const auto* entry = thread_calibration(handle).find(thread_key_view(key));
  return entry == nullptr ? 0 : entry->choice();
}

// [[Rcpp::export(.sm_thread_start, rng = false)]]
int sm_thread_start(SEXP handle, SEXP key, int budget, double saved) {
  return thread_calibration(handle).start(thread_key_view(key), budget, saved).choice();
}

// [[Rcpp::export(.sm_thread_record, rng = false)]]
SEXP sm_thread_record(SEXP handle, SEXP key, int used, double seconds) {
  auto* entry = thread_calibration(handle).find(thread_key_view(key));
  if (entry == nullptr) {
    return Rf_ScalarLogical(FALSE);
  }
  if (!entry->record(used, seconds)) {
    return R_NilValue;
  }

  const auto size = static_cast<R_xlen_t>(entry->size());
  Rcpp::IntegerVector candidates(size);
  Rcpp::NumericVector times(size);
  for (R_xlen_t index = 0; index < size; ++index) {
    const auto& trial = entry->trial(static_cast<std::size_t>(index));
    candidates[index] = trial.threads;
    times[index] = trial.minimum;
  }
  return Rcpp::List::create(Rcpp::_["best"] = entry->choice(), Rcpp::_["cand"] = candidates,
                            Rcpp::_["times"] = times);
}

// [[Rcpp::export(.sm_machine_fingerprint, rng = false)]]
std::string sm_machine_fingerprint(int openmp_procs) {
  return smflow::runtime::machine_fingerprint(openmp_procs);
}

// [[Rcpp::export(.sm_load_thread_calibrations, rng = false)]]
Rcpp::List sm_load_thread_calibrations(std::string path, std::string machine) {
  const auto records = smflow::runtime::load_thread_calibrations(path, machine);
  const auto n = static_cast<R_xlen_t>(records.size());
  Rcpp::List out(n);
  Rcpp::CharacterVector names(n);
  for (R_xlen_t i = 0; i < n; ++i) {
    const auto& r = records[static_cast<std::size_t>(i)];
    names[i] = r.hash;
    out[i] =
        Rcpp::List::create(Rcpp::_["best"] = r.best, Rcpp::_["cand"] = Rcpp::wrap(r.candidates),
                           Rcpp::_["times"] = Rcpp::wrap(r.times), Rcpp::_["at"] = r.at);
  }
  out.attr("names") = names;
  return out;
}

// [[Rcpp::export(.sm_save_thread_calibration, rng = false)]]
bool sm_save_thread_calibration(std::string path, std::string machine, std::string hash, int best,
                                Rcpp::IntegerVector cand, Rcpp::NumericVector times, double at) {
  smflow::runtime::ThreadCalibrationRecord rec;
  rec.hash = std::move(hash);
  rec.best = best;
  rec.candidates.assign(cand.begin(), cand.end());
  rec.times.assign(times.begin(), times.end());
  rec.at = at;
  return smflow::runtime::save_thread_calibration(path, machine, rec);
}

// [[Rcpp::export(.sm_load_gpu_probes, rng = false)]]
Rcpp::List sm_load_gpu_probes(std::string path) {
  const auto records = smflow::runtime::load_gpu_probes(path);
  const auto n = static_cast<R_xlen_t>(records.size());
  Rcpp::List out(n);
  Rcpp::CharacterVector names(n);
  for (R_xlen_t i = 0; i < n; ++i) {
    const auto& r = records[static_cast<std::size_t>(i)];
    names[i] = r.fingerprint;
    out[i] = Rcpp::List::create(Rcpp::_["ok"] = r.ok, Rcpp::_["reason"] = r.reason,
                                Rcpp::_["at"] = r.at);
  }
  out.attr("names") = names;
  return out;
}

// [[Rcpp::export(.sm_thread_calibration_key, rng = false)]]
std::string sm_thread_calibration_key(std::string structure, double individuals, int threads) {
  return smflow::threading::thread_calibration_key(structure, individuals, threads);
}

// [[Rcpp::export(.sm_save_gpu_probe, rng = false)]]
bool sm_save_gpu_probe(std::string path, std::string fingerprint, bool ok, std::string reason,
                       double at) {
  smflow::runtime::GpuProbeRecord rec;
  rec.fingerprint = std::move(fingerprint);
  rec.ok = ok;
  rec.reason = std::move(reason);
  rec.at = at;
  return smflow::runtime::save_gpu_probe(path, rec);
}
