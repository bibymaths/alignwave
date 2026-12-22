//! `alignwave view BUNDLE.awb`: [`crate::cmd_serve::run`] with a bundle.

use crate::args::ViewArgs;
use crate::common::CliResult;

pub fn run(args: ViewArgs) -> CliResult<()> {
    crate::cmd_serve::run(Some(&args.bundle), &args.server)
}
