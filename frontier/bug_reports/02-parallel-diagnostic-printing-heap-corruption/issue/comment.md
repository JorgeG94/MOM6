Cause, as read from the flang/MLIR source (not confirmed with a thread sanitizer):

MLIR runs some passes and the verifier on several functions in parallel (`llvm::StdThreadPool`). A diagnostic that attaches an op (`emitWarning`/`emitError` -> `Diagnostic::operator<<(Operation&)`) prints the op, and printing walks the FIR derived types. `fir::RecordType::print` keeps a set of record types currently being printed, to stop infinite recursion on cyclic types. The stack above shows the crash inside `SmallPtrSetImplBase::Grow`, called from `fir::RecordType::print`, with several threads printing at the same time.

Workaround: `-mmlir --mlir-disable-threading`.
