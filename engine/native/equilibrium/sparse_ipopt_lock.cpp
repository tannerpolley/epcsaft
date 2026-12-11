#include "equilibrium/sparse_ipopt_lock.hpp"

#include <mutex>

namespace {

// Both Engine images import this owner, including when they are loaded locally.
std::recursive_mutex& sparse_ipopt_mutex() {
    static std::recursive_mutex mutex;
    return mutex;
}

}  // namespace

void epcsaft_sparse_ipopt_lock() { sparse_ipopt_mutex().lock(); }
void epcsaft_sparse_ipopt_unlock() noexcept { sparse_ipopt_mutex().unlock(); }
