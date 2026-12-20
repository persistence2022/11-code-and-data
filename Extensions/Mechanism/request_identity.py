                                                                                   
from pathlib import Path
import hashlib,json
def validate_request_identity(original_path,actual_path,run):
    original_path=Path(original_path);actual_path=Path(actual_path)
    original=json.loads(original_path.read_text(encoding="utf-8-sig"))
    actual=json.loads(actual_path.read_text(encoding="utf-8-sig"))
    digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    assert run.get("Pass") is True,"Scientific producer did not pass"
    assert run["RequestSHA256"]==digest(actual_path),"Actual request hash differs from producer"
    assert set(actual)==set(original),"Request fields changed"
    assert {k:v for k,v in actual.items() if k!="ArchiveRoot"}=={k:v for k,v in original.items() if k!="ArchiveRoot"},"Only ArchiveRoot may change"
    assert isinstance(actual["ArchiveRoot"],str) and actual["ArchiveRoot"],"ArchiveRoot must be a nonempty path"
    return actual,{"Pass":True,"OriginalRequestSHA256":digest(original_path),"ActualRequestSHA256":digest(actual_path),"AllowedChangedField":"ArchiveRoot","OnlyArchiveRootChanged":True}
