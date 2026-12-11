//! Examples at the end of each command's `--help`. `tests/examples.rs` runs
//! every one, on e_coli_core.

pub const MAIN: &str = "\
Examples:
  fluxome info e_coli_core.xml
  fluxome find e_coli_core.xml glucose
  fluxome fba e_coli_core.xml --bounds EX_o2_e=0:     # anaerobic
  fluxome delete e_coli_core.xml --lethal --json

Tab completion, ids included: `source <(COMPLETE=zsh fluxome)` (or bash, fish)
Exit status: 0 success, 1 error, 2 usage error, 3 infeasible or unbounded";

pub const INFO: &str = "\
Examples:
  fluxome info e_coli_core.xml
  fluxome info e_coli_core.xml --json";

pub const FIND: &str = "\
Examples:
  fluxome find e_coli_core.xml glucose
  fluxome find e_coli_core.xml atp --json";

pub const SHOW: &str = "\
Examples:
  fluxome show e_coli_core.xml PFK
  fluxome show e_coli_core.xml atp_c        # every reaction that makes or uses ATP
  fluxome show e_coli_core.xml b1779,PGI --json";

pub const FBA: &str = "\
Examples:
  fluxome fba e_coli_core.xml
  fluxome fba e_coli_core.xml --summary
  fluxome fba e_coli_core.xml --objective EX_ac_e
  fluxome fba e_coli_core.xml --bounds EX_o2_e=0: --knockout PFL";

pub const PFBA: &str = "\
Examples:
  fluxome pfba e_coli_core.xml
  fluxome pfba e_coli_core.xml --fraction 0.95 --json";

pub const FVA: &str = "\
Examples:
  fluxome fva e_coli_core.xml
  fluxome fva e_coli_core.xml PGI,PFK --fraction 0.9
  fluxome fva e_coli_core.xml EX_ac_e --loopless";

pub const DELETE: &str = "\
Examples:
  fluxome delete e_coli_core.xml --lethal
  fluxome delete e_coli_core.xml b1779,b4025
  fluxome delete e_coli_core.xml PGI,PFK --reactions --pairs
  fluxome delete e_coli_core.xml b4025 --moma";

pub const SAMPLE: &str = "\
Examples:
  fluxome sample e_coli_core.xml -n 500
  fluxome sample e_coli_core.xml -n 100 --fraction 0.9 --seed 1 --tsv";

pub const ENVELOPE: &str = "\
Examples:
  fluxome envelope e_coli_core.xml EX_ac_e
  fluxome envelope e_coli_core.xml EX_succ_e --x EX_o2_e --points 10";

pub const PLANE: &str = "\
Examples:
  fluxome plane e_coli_core.xml EX_glc__D_e EX_o2_e
  fluxome plane e_coli_core.xml EX_glc__D_e EX_o2_e --points 10 --json";

pub const MEDIUM: &str = "\
Examples:
  fluxome medium e_coli_core.xml
  fluxome medium e_coli_core.xml --growth 0.5 --minimize-components";

pub const CHECK: &str = "\
Examples:
  fluxome check e_coli_core.xml
  fluxome check e_coli_core.xml --quick --all";

pub const GAPFILL: &str = "\
Examples:
  fluxome gapfill e_coli_core.xml universal.xml --growth 0.5
  fluxome gapfill e_coli_core.xml universal.xml --exchanges --alternatives 3";

pub const OPTKNOCK: &str = "\
Examples:
  fluxome optknock e_coli_core.xml EX_succ_e
  fluxome optknock e_coli_core.xml EX_ac_e -k 2 --min-growth 0.1 --candidates PFL,PTAr,ACKr,LDH_D";

pub const COMMUNITY: &str = "\
Examples:
  fluxome community e_coli_core.xml e_coli_core.xml --names a,b";

pub const FASTCC: &str = "\
Examples:
  fluxome fastcc e_coli_core.xml
  fluxome fastcc e_coli_core.xml --out consistent.json";

pub const FASTCORE: &str = "\
Examples:
  fluxome fastcore e_coli_core.xml PGI PFK BIOMASS_Ecoli_core_w_GAM
  fluxome fastcore e_coli_core.xml @core.txt --out tissue.json";

pub const DFBA: &str = "\
Examples:
  fluxome dfba e_coli_core.xml --metabolite EX_glc__D_e=10
  fluxome dfba e_coli_core.xml --metabolite EX_glc__D_e=10 --uptake EX_glc__D_e=10:0.015 --until 8";

pub const EFLUX: &str = "\
Examples:
  fluxome eflux e_coli_core.xml expression.tsv
  fluxome eflux e_coli_core.xml expression.tsv --normalize p95 --pfba";

pub const GIMME: &str = "\
Examples:
  fluxome gimme e_coli_core.xml expression.tsv
  fluxome gimme e_coli_core.xml expression.tsv --threshold 5 --fraction 0.8";

pub const IMAT: &str = "\
Examples:
  fluxome imat e_coli_core.xml expression.tsv
  fluxome imat e_coli_core.xml expression.tsv --low 2 --high 8";

pub const CONVERT: &str = "\
Examples:
  fluxome convert e_coli_core.xml e_coli_core.json
  fluxome convert e_coli_core.xml anaerobic.xml --bounds EX_o2_e=0:";
