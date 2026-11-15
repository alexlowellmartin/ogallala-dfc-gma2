from pathlib import Path

from aquifer_monitoring.data.twdb import WL_COLUMNS, parse_water_level_line, read_wells

HDR = ",".join(WL_COLUMNS[:20]) + ",Remarks,Comments,Copy of Remarks"


def test_simple_row():
    line = ("0140301,Historical,Dallam,North Plains GCD,36.49,-103.03,470,Ogallala,"
            "121OGLL - Ogallala Formation,Publishable,12,23,1974,1974-12-23,,130,4572,1,"
            "Texas Water Development Board,Steel Tape,,,")
    rec = parse_water_level_line(line)
    assert len(rec) == len(WL_COLUMNS)
    assert rec[9] == "Publishable" and rec[15] == "130" and rec[16] == "4572"


def test_commas_in_aquifer_code_and_remarks():
    line = ("0140301,Historical,Dallam,North Plains GCD,36.49,-103.03,470,Ogallala/Rita Blanca,"
            "121OGDP - Ogallala Formation, Dakota Group and Purgatoire Formation,Questionable,"
            "1,22,1976,1976-01-22,,133.04,4568.96,1,Texas Water Development Board,Steel Tape,"
            ' Well pumped recently,"Pipe 2" wide, cap removed, Well pumped recently')
    rec = parse_water_level_line(line)
    assert rec[8] == "121OGDP - Ogallala Formation, Dakota Group and Purgatoire Formation"
    assert rec[9] == "Questionable"
    assert rec[16] == "4568.96"
    assert rec[19] == "Steel Tape"
    assert "cap removed" in rec[20]


def test_non_publishable_status_spelling():
    line = ("0240405,GCD Current Sensor,Sherman,North Plains GCD,36.42,-102.11,475,Ogallala,"
            "121OGLL - Ogallala Formation,Non-Publishable,8,26,2023,2023-08-26,,281.54,3462.46,"
            "1,Groundwater Conservation District,Transducer,,,")
    assert parse_water_level_line(line)[9] == "Non-Publishable"


def test_unparseable_row_returns_none():
    assert parse_water_level_line("garbage,row,without,status") is None


def test_read_wells_truncates_at_remarks_and_drops_names(tmp_path: Path):
    hdr = ('"StateWellNumber","OwnerName","Latitude","Longitude","WellDepth",'
           '"LandSurfaceElevation","Remarks","Extra"')
    good = '"0000001","A Person","35.1","-101.2","300","3500","fine","x"'
    bad = '"0000002","B Person","35.2","-101.3","250","3400","Owner\'s "old field" well, ok","x"'
    f = tmp_path / "w.csv"
    f.write_text("\n".join([hdr, good, bad]) + "\n", encoding="utf-8")
    df, irregular = read_wells(f)
    assert "OwnerName" not in df.columns and "Remarks" not in df.columns
    assert irregular == 1
    assert df["LandSurfaceElevation"].tolist() == [3500, 3400]
