#pragma once

#if defined(_WIN32)
#if defined(EPCSAFT_IPOPT_LOCK_BUILD)
#define EPC_IPOPT_LOCK_API __declspec(dllexport)
#else
#define EPC_IPOPT_LOCK_API __declspec(dllimport)
#endif
#else
#define EPC_IPOPT_LOCK_API __attribute__((visibility("default")))
#endif

extern "C" {
EPC_IPOPT_LOCK_API void epcsaft_sparse_ipopt_lock();
EPC_IPOPT_LOCK_API void epcsaft_sparse_ipopt_unlock() noexcept;
}
#undef EPC_IPOPT_LOCK_API
