import Dyadic.Data.Part000
import Dyadic.Data.Part001
import Dyadic.Data.Part002
import Dyadic.Data.Part003
import Dyadic.Data.Part004
import Dyadic.Data.Part005
import Dyadic.Data.Part006
import Dyadic.Data.Part007
import Dyadic.Data.Part008
import Dyadic.Data.Part009
import Dyadic.Data.Part010
import Dyadic.Data.Part011
import Dyadic.Data.Part012
import Dyadic.Data.Part013
import Dyadic.Data.Part014

set_option maxRecDepth 16384
set_option maxHeartbeats 0

namespace Dyadic.Certificate
open Dyadic

def rows : List Cell := part000 ++ part001 ++ part002 ++ part003 ++ part004 ++ part005 ++ part006 ++ part007 ++ part008 ++ part009 ++ part010 ++ part011 ++ part012 ++ part013 ++ part014

def finalState : State := gate235

theorem checked : scan initial rows = finalState := by
  change scan gate000 rows = gate235
  simp only [rows, scan_append, checkPart000, checkPart001, checkPart002, checkPart003, checkPart004, checkPart005, checkPart006, checkPart007, checkPart008, checkPart009, checkPart010, checkPart011, checkPart012, checkPart013, checkPart014]

theorem valid : finalState.valid = true := rfl
theorem count : finalState.count = 22491 := rfl
theorem pairs : finalState.pairs = 143273 := rfl
theorem mass : finalState.mass = 60583285803317646784955235382423270618469768 := rfl

theorem decimalHead : 42411500824 * finalState.mass * 1000000000 < 428238013 * 10000000000 * (B*S^2) := by decide

end Dyadic.Certificate
