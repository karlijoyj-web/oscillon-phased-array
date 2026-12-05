"""Build a fixed-radius rectangle variant from the pinned upstream C source."""
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
UPSTREAM = HERE / "upstream"


def git_blob(data):
    return hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"Upstream code differs around {old[:45]}")
    return text.replace(old, new)


def main():
    original = (UPSTREAM / "phased_array_2d.c").read_bytes()
    assert git_blob(original) == "bb3cc4a31a1e0cc874f8fcaab5434fd458745b3f"
    assert git_blob((UPSTREAM / "osc2d_eighth.bin").read_bytes()) == "f6aeeb3e78627e5792ec23af7935e870b10b06dc"
    code = original.decode()
    code = replace_once(code, "    const int N_TH = 512;", "    enum { N_TH = 512 };")
    code = replace_once(code, "[dump_movie=0]\\n", "[dump_movie=0] [corner_slide_degrees=0] [rotation_degrees=0]\\n")
    before = """    double cx[4] = { +h, +h, -h, -h };
    double cy[4] = { +h, -h, -h, +h };"""
    after = """    /* A fixed-radius rectangle. Opposite corners remain antipodal.
     * A positive slide narrows the horizontal side and widens the vertical side.
     * Rotation changes the orientation relative to the Cartesian mesh. */
    double slide = (argc >= 10 ? atof(argv[9]) : 0.0) * M_PI / 180.0;
    double rotation = (argc >= 11 ? atof(argv[10]) : 0.0) * M_PI / 180.0;
    double half_width  = h * (cos(slide) - sin(slide));
    double half_height = h * (cos(slide) + sin(slide));
    double cx[4] = { half_width, half_width, -half_width, -half_width };
    double cy[4] = { half_height, -half_height, -half_height, half_height };
    for (int corner = 0; corner < 4; ++corner) {
        double x = cx[corner], y = cy[corner];
        cx[corner] = cos(rotation) * x - sin(rotation) * y;
        cy[corner] = sin(rotation) * x + cos(rotation) * y;
    }"""
    code = replace_once(code, before, after)
    # The original quadrant cut in this final diagnostic would clip a rotated core.
    code = replace_once(code, "if (y <= 0.0 || y > R_det) continue;", "if (fabs(y - cy[0]) >= 9.0) continue;")
    code = replace_once(code, "if (x <= 0.0 || x > R_det) continue;", "if (fabs(x - cx[0]) >= 9.0) continue;")
    target = HERE / "rectangle.c"
    if target.exists():
        assert target.read_bytes() == code.encode(), "Edited local derivative already present"
    else:
        target.write_bytes(code.encode())


if __name__ == "__main__":
    main()
