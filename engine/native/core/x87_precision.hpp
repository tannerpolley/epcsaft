#pragma once
#include <cfloat>

namespace epcsaft::core {

// A foreign numerical library may leave x87 arithmetic in 53-bit mode even
// though long double still has the 80-bit type and its 64-bit epsilon.
class ScopedX87Precision final {
#if (defined(__i386__) || defined(__x86_64__)) && (defined(__GNUC__) || defined(__clang__)) && LDBL_MANT_DIG == 64 && LDBL_MAX_EXP == 16384
    static constexpr unsigned short precision_mask = 0x0300;
    unsigned short caller_;

    static void set(unsigned short word) noexcept {
        asm volatile("fldcw %0" : : "m"(word) : "memory");
    }

public:
    ScopedX87Precision() noexcept {
        asm volatile("fnstcw %0" : "=m"(caller_));
        if ((caller_ & precision_mask) != precision_mask) set(static_cast<unsigned short>(caller_ | precision_mask));
    }
    ~ScopedX87Precision() {
        if ((caller_ & precision_mask) != precision_mask) set(caller_);
    }
    ScopedX87Precision(const ScopedX87Precision&) = delete;
    ScopedX87Precision& operator=(const ScopedX87Precision&) = delete;
#endif
};

}  // namespace epcsaft::core
