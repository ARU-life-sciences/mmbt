//! bedtools' command lines given to mmbt. People and agents who know
//! bedtools type `-a A -b B -wa -sorted` by habit. clap would read `-wa`
//! as `-w -a` and complain about the wrong letter, and `-header` as
//! `-h ...`, printing the help and exiting 0 as if it had run. So such
//! words are caught before clap, and answered with the mmbt command line
//! that gives the same output.

use std::ffi::OsString;

/// The commands that take A and B.
const OVERLAP: [&str; 4] = ["intersect", "join", "filter", "count"];

/// bedtools options mmbt has no equivalent of yet.
const UNSUPPORTED: [&str; 6] = ["-split", "-names", "-filenames", "-C", "-bed", "-ubam"];

/// bedtools options that change nothing in mmbt's output.
const NOT_NEEDED: [&str; 3] = ["-nonamecheck", "-nobuf", "-iobuf"];

/// Whether `w` is bedtools' word, not mmbt's, in command `cmd` (`a_given`:
/// `-a` is on the line, so `-b` is bedtools' B file even in `join`, where
/// mmbt's `-b` is `--bp`).
fn is_bedtools(cmd: &str, w: &str, a_given: bool) -> bool {
    let overlap = OVERLAP.contains(&cmd);
    match w {
        "-header" | "-sorted" | "-sortout" | "-faidx" | "-delim" | "-prec" | "-wa" | "-wb" | "-wo" | "-wao"
        | "-loj" => true,
        "-i" => !overlap,
        "-a" | "-u" | "-c" => overlap,
        "-b" => overlap && (cmd != "join" || a_given),
        "-v" => overlap && cmd != "filter",
        _ => UNSUPPORTED.contains(&w) || NOT_NEEDED.contains(&w),
    }
}

/// Whether option `w` of command `cmd` takes the next word as its value.
fn takes_value(cmd: &str, w: &str, a_given: bool) -> bool {
    let overlap = OVERLAP.contains(&cmd);
    match w {
        "-j" | "--threads" | "--output" | "-g" | "--genome" | "-faidx" | "-iobuf" | "-names" => true,
        "-f" | "-F" | "--frac-a" | "--frac-b" | "-a" => overlap,
        "-b" => overlap && (cmd != "join" || a_given),
        "-i" | "-d" | "--distance" | "-S" | "--only-strand" | "-c" | "--columns" | "-o" | "--ops" | "--delim"
        | "--prec" | "-delim" | "-prec" => !overlap,
        _ => false,
    }
}

/// A word as it would be typed in a shell.
fn quote(w: &str) -> String {
    let plain = !w.is_empty() && w.bytes().all(|b| b.is_ascii_alphanumeric() || b"_./:=+,-@%^".contains(&b));
    if plain { w.to_string() } else { format!("'{}'", w.replace('\'', r"'\''")) }
}

/// mmbt's line for bedtools' line `cmd rest` (`rest`: the words after the
/// command), and notes on what it left out.
fn translate(cmd: &str, rest: &[String], a_given: bool) -> (String, Vec<String>) {
    let overlap = OVERLAP.contains(&cmd);
    let (mut a, mut b) = (None, None);
    let (mut files, mut flags, mut modes) = (Vec::new(), Vec::new(), Vec::new());
    let (mut unsupported, mut dropped) = (Vec::new(), Vec::new());
    let mut i = 0;
    while i < rest.len() {
        let w = rest[i].as_str();
        let next = rest.get(i + 1).cloned();
        let mut skip = 1;
        match w {
            "--" => {
                files.extend(rest[i + 1..].iter().cloned());
                break;
            }
            "-a" if overlap => (a, skip) = (next, 2),
            "-b" if overlap && (cmd != "join" || a_given) => (b, skip) = (next, 2),
            "-i" if !overlap => {
                files.extend(next);
                skip = 2;
            }
            "-wa" | "-wb" | "-wo" | "-wao" | "-loj" | "-u" | "-c" if overlap => modes.push(w),
            "-v" if overlap && cmd != "filter" => modes.push(w),
            "-sorted" => flags.push("--sorted".to_string()),
            "-sortout" => flags.push("--sort-hits".to_string()),
            "-header" => flags.push("--header".to_string()),
            "-faidx" | "-delim" | "-prec" => {
                flags.push(if w == "-faidx" { "-g".to_string() } else { format!("-{w}") });
                flags.extend(next);
                skip = 2;
            }
            _ if UNSUPPORTED.contains(&w) => {
                unsupported.push(w.to_string());
                if w == "-names" {
                    skip = 2;
                }
            }
            _ if NOT_NEEDED.contains(&w) => {
                dropped.push(w.to_string());
                if w == "-iobuf" {
                    skip = 2;
                }
            }
            _ if takes_value(cmd, w, a_given) => {
                flags.push(w.to_string());
                flags.extend(next);
                skip = 2;
            }
            _ if !w.starts_with('-') || w == "-" => files.push(w.to_string()),
            _ => flags.push(w.to_string()),
        }
        i += skip;
    }
    // A and B: from -a and -b, else the words in order
    let mut words = files.into_iter();
    let mut line = vec!["mmbt".to_string()];
    let has = |m: &str| modes.contains(&m);
    let (new_cmd, mode_flags): (&str, &[&str]) = if !overlap || modes.is_empty() {
        (cmd, &[])
    } else if has("-c") {
        ("count", &[])
    } else if has("-u") {
        ("filter", &[])
    } else if has("-v") {
        ("filter", &["--invert"])
    } else if has("-wao") {
        ("join", &["--keep-unmatched", "--bp"])
    } else if has("-wo") {
        ("join", &["--bp"])
    } else if has("-loj") {
        ("join", &["--keep-unmatched"])
    } else if has("-wa") && has("-wb") {
        ("join", &[])
    } else if has("-wb") {
        ("join", &["--part"])
    } else {
        ("intersect", &["--whole"])
    };
    line.push(new_cmd.to_string());
    if overlap {
        line.push(a.or_else(|| words.next()).unwrap_or_else(|| "A".to_string()));
        line.push(b.or_else(|| words.next()).unwrap_or_else(|| "B".to_string()));
    }
    line.extend(words);
    line.extend(mode_flags.iter().map(|s| s.to_string()));
    line.extend(flags);
    let mut notes = Vec::new();
    if !unsupported.is_empty() {
        notes.push(format!(
            "mmbt has no {} yet: the line above leaves it out, so its output differs from bedtools'",
            unsupported.join(", ")
        ));
    }
    if !dropped.is_empty() {
        notes.push(format!("{} changes nothing in mmbt and is left out", dropped.join(", ")));
    }
    (line.iter().map(|w| quote(w)).collect::<Vec<_>>().join(" "), notes)
}

/// The message for a command line (`args`: without the program name) that
/// uses bedtools' syntax; `None` if it does not.
pub fn hint(args: &[OsString]) -> Option<String> {
    let words: Vec<String> = args.iter().map(|a| a.to_string_lossy().into_owned()).collect();
    let ci = words.iter().position(|w| !w.starts_with('-'))?;
    let cmd = words[ci].as_str();
    if !OVERLAP.contains(&cmd) && cmd != "sort" && cmd != "merge" {
        return None;
    }
    let rest = &words[ci + 1..];
    let a_given = OVERLAP.contains(&cmd) && rest.iter().take_while(|w| *w != "--").any(|w| w == "-a");
    let mut found: Vec<&str> = Vec::new();
    let mut i = 0;
    while i < rest.len() {
        let w = rest[i].as_str();
        if w == "--" {
            break;
        }
        if is_bedtools(cmd, w, a_given) && !found.contains(&w) {
            found.push(w);
        }
        i += if takes_value(cmd, w, a_given) { 2 } else { 1 };
    }
    if found.is_empty() {
        return None;
    }
    let (line, notes) = translate(cmd, rest, a_given);
    let list = |ws: Vec<String>| match ws.len() {
        1 => ws[0].clone(),
        n => format!("{} and {}", ws[..n - 1].join(", "), ws[n - 1]),
    };
    let named = list(found.iter().map(|w| format!("`{w}`")).collect());
    // why mmbt differs, for the words given
    let mut why = Vec::new();
    if found.iter().any(|w| matches!(*w, "-a" | "-b" | "-i")) {
        why.push("mmbt takes the files as arguments".to_string());
    }
    if found.iter().any(|w| matches!(*w, "-wa" | "-wb" | "-wo" | "-wao" | "-loj" | "-u" | "-v" | "-c")) {
        why.push("each output mode is a command of its own".to_string());
    }
    if found.iter().any(|w| matches!(*w, "-header" | "-sorted" | "-sortout" | "-faidx" | "-delim" | "-prec")) {
        why.push("its long options have two dashes".to_string());
    }
    let why = if why.is_empty() { String::new() } else { format!(": {}", list(why)) };
    let same = if notes.iter().any(|n| n.starts_with("mmbt has no")) { "The nearest in mmbt" } else { "The same output from mmbt" };
    let mut m = format!(
        "{named} {} bedtools' syntax, not mmbt's{why}. {same}:\n\n    {line}\n",
        if found.len() == 1 { "is" } else { "are" }
    );
    for n in notes {
        m.push_str(&format!("\n{n}."));
    }
    m.push_str("\n`mmbt --help` lists bedtools' command lines beside mmbt's.");
    Some(m)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn line(s: &str) -> Option<String> {
        let args: Vec<OsString> = s.split_whitespace().map(OsString::from).collect();
        hint(&args).map(|m| m.lines().find(|l| l.starts_with("    mmbt")).expect("a line").trim().to_string())
    }

    #[test]
    fn bedtools_lines_become_mmbt_lines() {
        let cases = [
            ("intersect -a a.bed -b b.bed", "mmbt intersect a.bed b.bed"),
            ("intersect -a a.bed -b b.bed -wa", "mmbt intersect a.bed b.bed --whole"),
            ("intersect -a a.bed -b b.bed -wa -wb -sorted", "mmbt join a.bed b.bed --sorted"),
            ("intersect a.bed b.bed -wb", "mmbt join a.bed b.bed --part"),
            ("intersect -a a.bed -b b.bed -wo -s", "mmbt join a.bed b.bed --bp -s"),
            ("intersect -a a.bed -b b.bed -wao", "mmbt join a.bed b.bed --keep-unmatched --bp"),
            ("join -a a.bed -b b.bed -loj", "mmbt join a.bed b.bed --keep-unmatched"),
            ("intersect -a a.bed -b b.bed -u -f 0.5 -r", "mmbt filter a.bed b.bed -f 0.5 -r"),
            ("intersect -a a.bed -b b.bed -v", "mmbt filter a.bed b.bed --invert"),
            ("intersect -a a.bed -b b.bed -c -sorted -g g.txt", "mmbt count a.bed b.bed --sorted -g g.txt"),
            ("intersect a.bed b.bed -header", "mmbt intersect a.bed b.bed --header"),
            ("count a.bed b.bed -header -j 4", "mmbt count a.bed b.bed --header -j 4"),
            ("intersect -a a.bed -b b.bed -sortout", "mmbt intersect a.bed b.bed --sort-hits"),
            ("sort -i x.bed -faidx g.fai", "mmbt sort x.bed -g g.fai"),
            ("merge -i x.bed -c 4,5 -o collapse,mean -delim ;", "mmbt merge x.bed -c 4,5 -o collapse,mean --delim ';'"),
            ("merge -i x.bed -d -10", "mmbt merge x.bed -d -10"),
            ("intersect -a a.bed -b b.bed -split -wa", "mmbt intersect a.bed b.bed --whole"),
            ("intersect -b b.bed -wa", "mmbt intersect A b.bed --whole"),
        ];
        for (bt, want) in cases {
            assert_eq!(line(bt).as_deref(), Some(want), "{bt}");
        }
    }

    #[test]
    fn mmbt_lines_pass() {
        for s in [
            "intersect a.bed b.bed",
            "intersect a.bed b.bed --whole -f 0.5 -r -s",
            "join a.bed b.bed -b -k",
            "join a.bed b.bed --bp --sorted -g g.txt",
            "filter a.bed b.bed -v",
            "count a.bed b.bed -j 4 --output out.bed",
            "merge x.bed -c 4 -o count",
            "merge x.bed -d -10 -S -",
            "merge x.bed -c 6 -o distinct -s",
            "sort x.bed -g g.txt --header",
            "intersect -- -wa b.bed",
            "--help",
            "parse x.bed",
        ] {
            assert_eq!(line(s), None, "{s}");
        }
    }

    #[test]
    fn notes_say_what_is_left_out() {
        let args: Vec<OsString> = "intersect -a a -b b -split -nonamecheck".split(' ').map(OsString::from).collect();
        let m = hint(&args).expect("a hint");
        assert!(m.contains("mmbt has no -split yet"), "{m}");
        assert!(m.contains("-nonamecheck changes nothing"), "{m}");
    }
}
