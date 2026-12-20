                                                                        

                                                                               
                                                                                 
   
import argparse
import hashlib
import json
import math
import os
from pathlib import Path


def objects(value):
    if value is None or value == []:
        return []
    return [value] if isinstance(value, dict) else value


def rows(value, width):
    if value is None or value == []:
        return []
    if isinstance(value[0], (int, float)):
        value = [value]
    if any(len(row) != width for row in value):
        raise ValueError("Expected rows of width {}".format(width))
    return value


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def norm(v):
    return math.sqrt(sum(x*x for x in v))


def cross(a, b):
    return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]


def f(value):
    value = float(value)
    if not math.isfinite(value):
        raise ValueError("Nonfinite numerical input")
    return "{:.16g}".format(value)


def group_list(case):
    groups = case.get("gravity_groups", [])
    return [groups] if isinstance(groups, str) else groups


def export(model_path, inp_path, modes=12):
    model_path, inp_path = Path(model_path).resolve(), Path(inp_path).resolve()
    fresh_root = Path(__file__).resolve().parents[2]
    for path in (model_path, inp_path):
        if os.path.commonpath([str(fresh_root), str(path)]) != str(fresh_root):
            raise ValueError("Fresh writer only accepts sources/outputs inside {}".format(fresh_root))
    with open(model_path, encoding="utf-8-sig") as stream:
        model = json.load(stream)
    nodes = rows(model["nodes"], 3)
    elements = objects(model["elements"])
    cases = objects(model.get("cases", []))
    masses = objects(model.get("point_masses", []))
    links = objects(model.get("rigid_links", []))
    if not nodes or not elements:
        raise ValueError("Nonempty nodes/elements required")
    nnode, nelem = len(nodes), len(elements)
    valid_nodes = set(range(1, nnode+1))
    parent = {}
    for link in links:
        master, slave = int(link["master"]), int(link["slave"])
        if master not in valid_nodes or slave not in valid_nodes or master == slave or slave in parent:
            raise ValueError("Invalid or repeated rigid slave")
        parent[slave] = master

    def root(node):
        visited = set()
        while node in parent:
            if node in visited:
                raise ValueError("Rigid-link cycle")
            visited.add(node)
            node = parent[node]
        return node

    fixed = model.get("fixed_nodes", [])
    if isinstance(fixed, (int, float)):
        fixed = [fixed]
    fixed = [int(x) for x in fixed]
    if any(x not in valid_nodes for x in fixed):
        raise ValueError("Unknown fixed node")
    fixed_roots = sorted(set(root(node) for node in fixed))
    lines = ["*HEADING", "Fresh rebuild: independently generated B33 model, SI units",
             "** source_sha256="+digest(model_path), "*PREPRINT, ECHO=NO, MODEL=NO, HISTORY=NO, CONTACT=NO", "*NODE"]
    for i, xyz in enumerate(nodes, 1):
        lines.append("{}, {}".format(i, ", ".join(f(x) for x in xyz)))
    lines += ["*NSET, NSET=ALLNODES, GENERATE", "1, {}, 1".format(nnode),
              "*ELEMENT, TYPE=B33, ELSET=BEAMS"]
    beam_info, group_ids, gravity_ids = [], {}, {}
    for i, element in enumerate(elements, 1):
        a, b = int(element["n1"]), int(element["n2"])
        if a not in valid_nodes or b not in valid_nodes or a == b:
            raise ValueError("Invalid beam connectivity")
        lines.append("{}, {}, {}".format(i, a, b))
        delta = [nodes[b-1][j]-nodes[a-1][j] for j in range(3)]
        length = norm(delta)
        if length <= 1e-12:
            raise ValueError("Zero-length beam")
        x = [v/length for v in delta]
        approximate_y = list(element["local_y"])
        dot = sum(x[j]*approximate_y[j] for j in range(3))
        y = [approximate_y[j]-dot*x[j] for j in range(3)]
        ynorm = norm(y)
        if ynorm < 1e-10:
            raise ValueError("local_y parallel to beam")
        y = [v/ynorm for v in y]
        z = cross(x, y)
        diameter, thickness = float(element["outer_diameter_m"]), float(element["thickness_m"])
        if not 0 < thickness <= diameter/2:
            raise ValueError("Invalid circular tube section")
        area = math.pi/4*(diameter**2-(diameter-2*thickness)**2)
        inertia = math.pi/64*(diameter**4-(diameter-2*thickness)**4)
        E, G = float(element["young_pa"]), float(element["shear_pa"])
        density = float(element["density_kg_m3"])*float(element.get("mass_factor", 1))
        gravity_density = float(element["density_kg_m3"])*float(element.get("gravity_mass_factor", 1))
        if min(E, G, density, area, inertia) <= 0:
            raise ValueError("Nonpositive beam property")
        if gravity_density < 0:
            raise ValueError("Negative gravity density")
        group = str(element["group"])
        group_ids.setdefault(group, []).append(i)
        gravity_ids.setdefault((group, gravity_density/density), []).append(i)
        beam_info.append(dict(id=i, n1=a, n2=b, length_m=length, A_m2=area,
                              Iy_m4=inertia, Iz_m4=inertia, J_m4=2*inertia,
                              E_pa=E, G_pa=G, effective_density_kg_m3=density,
                              gravity_density_kg_m3=gravity_density, gravity_to_dynamic_ratio=gravity_density/density,
                              local_rotation=[x, y, z], group=group,
                              parent_id=element.get("parent_id", i), panel=element.get("panel", 0),
                              release_i_ry=bool(element.get("release_i_ry", False)),
                              release_j_ry=bool(element.get("release_j_ry", False))))
    for beam in beam_info:
        i = beam["id"]
        lines += ["*ELSET, ELSET=B{}".format(i), str(i),
                  "*BEAM GENERAL SECTION, SECTION=GENERAL, ELSET=B{}, DENSITY={}".format(i, f(beam["effective_density_kg_m3"])),
                  ", ".join(f(v) for v in [beam["A_m2"], beam["Iy_m4"], 0, beam["Iz_m4"], beam["J_m4"]]),
                  ", ".join(f(v) for v in beam["local_rotation"][1]),
                  "{}, {}".format(f(beam["E_pa"]), f(beam["G_pa"]))]
                                                                            
                                                                       
                                                                           
    lines += ["*NORMAL, TYPE=ELEMENT"]
    for beam in beam_info:
        for node in (beam["n1"], beam["n2"]):
            lines.append("{}, {}, {}".format(beam["id"], node, ", ".join(f(v) for v in beam["local_rotation"][2])))
    releases = []
    for beam in beam_info:
        for end in ("i", "j"):
            if beam["release_{}_ry".format(end)]:
                releases.append("{}, {}, M1".format(beam["id"], "S1" if end == "i" else "S2"))
    if releases:
        lines += ["*RELEASE"]+releases
    next_element = nelem+1
    point_info = []
    for mass in masses:
        node, value = int(mass["node"]), float(mass["mass_kg"])
        inertia = list(mass.get("inertia_kg_m2", [0, 0, 0]))
        if node not in valid_nodes or value < 0 or len(inertia) != 3 or min(inertia) < 0:
            raise ValueError("Invalid point mass/inertia")
        entry = dict(node=node, mass_kg=value, inertia_kg_m2=inertia, group=str(mass["group"]))
        if value > 0:
            eid = next_element; next_element += 1; entry["mass_element"] = eid
            lines += ["*ELEMENT, TYPE=MASS, ELSET=PM{}".format(eid), "{}, {}".format(eid, node),
                      "*MASS, ELSET=PM{}".format(eid), f(value)]
            group_ids.setdefault(entry["group"], []).append(eid)
            gravity_ids.setdefault((entry["group"], 1.0), []).append(eid)
        else:
            group_ids.setdefault(entry["group"], [])
        if any(value > 0 for value in inertia):
            eid = next_element; next_element += 1; entry["rotary_element"] = eid
            lines += ["*ELEMENT, TYPE=ROTARYI, ELSET=RI{}".format(eid), "{}, {}".format(eid, node),
                      "*ROTARY INERTIA, ELSET=RI{}".format(eid), ", ".join(f(v) for v in inertia+[0, 0, 0])]
        point_info.append(entry)
    group_names = {}
    for i, group in enumerate(sorted(group_ids), 1):
        if not group_ids[group]:
            continue
        name = "GROUP{:03d}".format(i); group_names[group] = name
        lines.append("*ELSET, ELSET="+name)
        labels = group_ids[group]
        for j in range(0, len(labels), 16):
            lines.append(", ".join(str(v) for v in labels[j:j+16]))
    gravity_sets = []
    for i, ((group, ratio), labels) in enumerate(sorted(gravity_ids.items()), 1):
        name = "GRAVSET{:04d}".format(i)
        lines.append("*ELSET, ELSET="+name)
        for j in range(0, len(labels), 16):
            lines.append(", ".join(str(v) for v in labels[j:j+16]))
        gravity_sets.append(dict(name=name, group=group, gravity_to_dynamic_ratio=ratio, elements=labels))
                                                                             
    flattened_links = []
    for slave in sorted(parent):
        master = root(slave)
        r = [nodes[slave-1][j]-nodes[master-1][j] for j in range(3)]
        skew = [[0, -r[2], r[1]], [r[2], 0, -r[0]], [-r[1], r[0], 0]]
        for dof in range(3):
            terms = [(slave, dof+1, 1), (master, dof+1, -1)]
            terms += [(master, j+4, skew[dof][j]) for j in range(3) if skew[dof][j] != 0]
            lines += ["*EQUATION", str(len(terms))]
            lines.append(", ".join("{}, {}, {}".format(n, d, f(c)) for n, d, c in terms))
        for dof in range(4, 7):
            lines += ["*EQUATION", "2", "{}, {}, 1., {}, {}, -1.".format(slave, dof, master, dof)]
        flattened_links.append(dict(master=master, slave=slave, offset_m=r))
    if fixed_roots:
        lines.append("*BOUNDARY")
        lines += ["{}, 1, 6, 0.".format(node) for node in fixed_roots]
    if modes > 0:
        lines += ["*STEP, NAME=MODES, PERTURBATION", "*FREQUENCY, EIGENSOLVER=LANCZOS, NORMALIZATION=MASS",
                  str(int(modes))+",", "*OUTPUT, FIELD", "*NODE OUTPUT, NSET=ALLNODES", "U, UR", "*END STEP"]
    case_info = []
    used_ids = set()
    for i, case in enumerate(cases, 1):
        case_id = str(case["id"])
        if case_id in used_ids:
            raise ValueError("Duplicate case ID")
        used_ids.add(case_id)
        step = "S{:04d}".format(i)
        lines += ["*STEP, NAME={}, PERTURBATION".format(step), "*STATIC"]
        loads = rows(case.get("nodal", []), 7)
        concentrated = []
        for row in loads:
            node = int(row[0])
            if node not in valid_nodes:
                raise ValueError("Unknown load node")
            for dof, value in enumerate(row[1:], 1):
                if value:
                    concentrated.append("{}, {}, {}".format(node, dof, f(value)))
        if concentrated:
            lines += ["*CLOAD"]+concentrated
        gravity = list(case.get("gravity_m_s2", [0, 0, 0]))
        if len(gravity) != 3:
            raise ValueError("Gravity requires three components")
        magnitude = norm(gravity); groups = group_list(case)
        if "all" in groups and len(groups) != 1:
            raise ValueError("gravity_groups 'all' must not be mixed with explicit groups")
        selected = sorted(group_ids) if groups == ["all"] else groups
        if any(group not in group_ids for group in selected):
            raise ValueError("Unknown gravity group in case "+case_id)
        if magnitude > 0:
            direction = [value/magnitude for value in gravity]
            loaded_sets = [record for record in gravity_sets if record["group"] in selected and record["gravity_to_dynamic_ratio"] > 0]
            if loaded_sets:
                lines.append("*DLOAD")
                lines += ["{}, GRAV, {}, {}".format(record["name"], f(magnitude*record["gravity_to_dynamic_ratio"]), ", ".join(f(v) for v in direction)) for record in loaded_sets]
        uniform_raw = rows(case.get("element_loads_global_N_m", []), 4)
        uniform_map = {}
        for row in uniform_raw:
            eid = int(row[0])
            if eid != row[0] or not 1 <= eid <= nelem or not all(math.isfinite(float(v)) for v in row):
                raise ValueError("Invalid global uniform line load")
            previous = uniform_map.setdefault(eid, [0.0, 0.0, 0.0])
            for axis in range(3):
                previous[axis] += float(row[axis+1])
        uniform = [[eid]+uniform_map[eid] for eid in sorted(uniform_map)]
        distributed = []
        for row in uniform:
            for axis, label in enumerate(("PX", "PY", "PZ"), 1):
                if row[axis]:
                    distributed.append("B{}, {}, {}".format(row[0], label, f(row[axis])))
        if distributed:
            lines += ["*DLOAD"]+distributed
        lines += ["*OUTPUT, FIELD", "*NODE OUTPUT, NSET=ALLNODES", "U, UR, RF, RM",
                  "*ELEMENT OUTPUT, ELSET=BEAMS", "NFORC, SF, SM", "*END STEP"]
        case_info.append(dict(id=case_id, step=step, nodal=loads, gravity_m_s2=gravity,
                              gravity_groups=groups, resolved_gravity_groups=selected,
                              element_loads_global_N_m=uniform, element_loads_global_raw_N_m=uniform_raw))
    inp_path.parent.mkdir(parents=True, exist_ok=True)
    inp_path.write_text("\n".join(lines)+"\n", encoding="ascii")
    manifest = dict(schema_version="abaqus-distributed-explicitnormal", model_source=str(model_path), model_sha256=digest(model_path),
                    inp_path=str(inp_path), inp_sha256=digest(inp_path), exporter_sha256=digest(__file__),
                    beam_type="B33", n_modes=int(modes), nodes=nodes, beams=beam_info, point_masses=point_info,
                    fixed_nodes=fixed, fixed_roots=fixed_roots, rigid_links=flattened_links, cases=case_info,
                    gravity_sets=gravity_sets,
                    distributed_load_note="Global PX/PY/PZ force per undeformed beam length, N/m. Duplicate input element rows are summed before DLOAD emission.",
                    beam_normal_note="Every B33 element endpoint explicitly receives n2=local_rotation[2] via NORMAL,TYPE=ELEMENT; no automatic normal averaging or unintended initial curvature at piecewise-straight member joints.",
                    beam_mass_kg=sum(b["effective_density_kg_m3"]*b["A_m2"]*b["length_m"] for b in beam_info),
                    beam_gravity_mass_kg=sum(b["gravity_density_kg_m3"]*b["A_m2"]*b["length_m"] for b in beam_info),
                    point_mass_kg=sum(m["mass_kg"] for m in point_info),
                    policy="Fresh JSON only; independently written exporter; no legacy source/results read",
                    mass_note="Dynamic density=rho*mass_factor. GRAV acceleration is separately scaled by gravity_mass_factor/mass_factor. Point masses use scale 1. B33 3-point quadrature and torsional rotary inertia only.")
    manifest_path = inp_path.with_suffix(".manifest.json")
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    return manifest_path


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("model")
    parser.add_argument("inp")
    parser.add_argument("--modes", type=int, default=12)
    args = parser.parse_args()
    print(export(args.model, args.inp, args.modes))
