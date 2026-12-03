// Numeric identifiers shared by model planning and batch execution.

#ifndef SMFLOW_DETAIL_CASHFLOW_KIND_H
#define SMFLOW_DETAIL_CASHFLOW_KIND_H

namespace smflow {
namespace model {

enum Kind { STATE_RATE = 0, TRANSITION_LUMP = 1, SCHEDULED_EVENT = 2, DURATION_EVENT = 3 };

}  // namespace model
}  // namespace smflow

#endif  // SMFLOW_DETAIL_CASHFLOW_KIND_H
