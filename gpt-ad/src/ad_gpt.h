#pragma once

// The GPT headers are not self-guarded (elem.h includes gps.h, axis.h, ...).
// Include them through this single guarded header in the AD translation units.
#include "elem.h"
