// Thread-safe bounded LRU cache for in-process compiled IR modules (smflow/jit.h).

#ifndef SMFLOW_RUNTIME_IR_CACHE_H
#define SMFLOW_RUNTIME_IR_CACHE_H

#include <smflow/jit.h>

#include <cstddef>
#include <list>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace smflow {
namespace runtime {

// Bounded LRU cache of compiled in-process IR modules keyed by canonical
// expression/input/stage key. Evicted modules remain safely callable while any
// external owner holds its std::shared_ptr<smflow::jit::CompiledIr>.
class IrJitCache {
 public:
  static constexpr std::size_t kDefaultCapacity = 256u;

  explicit IrJitCache(std::size_t capacity = kDefaultCapacity) : capacity_(capacity) {}

  std::shared_ptr<smflow::jit::CompiledIr> get(const std::string& key) {
    std::lock_guard<std::mutex> lock(mu_);
    const auto it = map_.find(key);
    if (it == map_.end()) {
      return nullptr;
    }
    lru_.splice(lru_.begin(), lru_, it->second);
    return it->second->second;
  }

  void put(const std::string& key, std::shared_ptr<smflow::jit::CompiledIr> mod) {
    if (!mod || !mod->ok() || capacity_ == 0) {
      return;
    }
    std::lock_guard<std::mutex> lock(mu_);
    const auto it = map_.find(key);
    if (it != map_.end()) {
      it->second->second = std::move(mod);
      lru_.splice(lru_.begin(), lru_, it->second);
      return;
    }
    while (lru_.size() >= capacity_) {
      map_.erase(lru_.back().first);
      lru_.pop_back();
    }
    lru_.emplace_front(key, std::move(mod));
    map_.emplace(lru_.front().first, lru_.begin());
  }

  void clear() {
    std::lock_guard<std::mutex> lock(mu_);
    map_.clear();
    lru_.clear();
  }

  std::size_t size() const {
    std::lock_guard<std::mutex> lock(mu_);
    return map_.size();
  }

 private:
  using Entry = std::pair<std::string, std::shared_ptr<smflow::jit::CompiledIr>>;

  std::size_t capacity_;
  mutable std::mutex mu_;
  std::list<Entry> lru_;
  std::unordered_map<std::string, std::list<Entry>::iterator> map_;
};

inline IrJitCache& global_ir_jit_cache() {
  static IrJitCache cache;
  return cache;
}

inline std::string ir_compile_cache_key(const ir::Graph& graph, int out,
                                        const std::vector<std::string>& data_names,
                                        const std::vector<std::string>& param_names,
                                        bool allow_jit) {
  std::string key = ir::key_text(graph, {out});
  for (const auto* names : {&data_names, &param_names}) {
    key += "|";
    for (std::size_t i = 0; i < names->size(); ++i) {
      if (i > 0) {
        key += ",";
      }
      key += (*names)[i];
    }
  }
  key += allow_jit ? "|1" : "|0";
  return key;
}

// Look up `cache_key` in the process-wide LRU cache (when non-empty), or
// compile via smflow::jit::compile() and insert on success.
inline std::shared_ptr<smflow::jit::CompiledIr> compile_ir_cached(
    const smflow::ir::Graph& g, int out, const std::vector<std::string>& data_names,
    const std::vector<std::string>& param_names, bool allow_jit,
    const smflow::jit::StageConfig& stage, const std::string& cache_key) {
  if (!cache_key.empty()) {
    if (auto hit = global_ir_jit_cache().get(cache_key)) {
      return hit;
    }
  }
  auto mod = smflow::jit::compile(g, out, data_names, param_names, allow_jit, stage);
  if (mod && mod->ok() && !cache_key.empty()) {
    global_ir_jit_cache().put(cache_key, mod);
  }
  return mod;
}

}  // namespace runtime
}  // namespace smflow

#endif  // SMFLOW_RUNTIME_IR_CACHE_H
