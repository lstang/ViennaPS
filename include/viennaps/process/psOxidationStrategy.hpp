#pragma once

#include "psProcessStrategy.hpp"

namespace viennaps {

VIENNAPS_TEMPLATE_ND(NumericType, D)
class OxidationStrategy : public ProcessStrategy<NumericType, D> {
public:
  DEFINE_CLASS_NAME(OxidationStrategy)

  ProcessResult execute(ProcessContext<NumericType, D> &context) override {
    // Contract for own-physics models: the model runs the entire process
    // inside `applyModel`, so it receives the total process duration in
    // `initialize` and `processTime` is advanced to that duration on
    // return. `psOxidation` overrides only `applyModel`; its inherited
    // no-op `initialize`/`finalize` keep its behaviour unchanged.
    context.model->initialize(context.domain, context.processDuration);
    context.model->applyModel(context.domain);
    context.processTime = context.processDuration;
    context.model->finalize(context.domain, context.processTime);
    return ProcessResult::SUCCESS;
  }

  bool canHandle(const ProcessContext<NumericType, D> &context) const override {
    return context.model->managesOwnPhysics();
  }
};

} // namespace viennaps
