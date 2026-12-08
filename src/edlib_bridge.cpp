#include "edlib.h"

#include <cstring>

extern "C" int cycsim_edlib_align_path(
    const char* ref_seq, int ref_len,
    const char* read_seq, int read_len,
    unsigned char* path, int path_capacity
) noexcept {
    const auto config =
        edlibNewAlignConfig(-1, EDLIB_MODE_NW, EDLIB_TASK_PATH, nullptr, 0);
    const auto result = edlibAlign(ref_seq, ref_len, read_seq, read_len, config);

    int length = 0;
    if (result.status == EDLIB_STATUS_OK &&
        result.alignment != nullptr &&
        result.alignmentLength > 0 &&
        result.alignmentLength <= path_capacity) {
        length = result.alignmentLength;
        std::memcpy(path, result.alignment, static_cast<std::size_t>(length));
    }

    edlibFreeAlignResult(result);
    return length;
}
