// Read-only: the MS2 scan and collision energy of the representative peak of every alignment spot.
// stdin: key TAB <alignment>.arf2 TAB output file. The peaks are read from <alignment>_PeakProperties beside it.
// Only the needed members of the MS-DIAL classes are declared, which keeps the memory use small.
using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using CompMs.Common.MessagePack;
using MessagePack;

[MessagePackObject]
public class SlimPeak
{
    [Key(0)] public int FileID { get; set; }
    [Key(1)] public string FileName { get; set; }
    [Key(2)] public int MasterPeakID { get; set; }
    [Key(9)] public int MS2RawSpectrumID { get; set; }
    [Key(10)] public Dictionary<int, double> MS2RawSpectrumID2CE { get; set; }
}

[MessagePackObject]
public class SlimSpot
{
    [Key(0)] public int MasterAlignmentID { get; set; }
    [Key(3)] public int RepresentativeFileID { get; set; }
}

[MessagePackObject]
public class SlimResult
{
    [Key(3)] public List<SlimSpot> AlignmentSpotProperties { get; set; }
}

static class Program
{
    static string Text(double x) { return x.ToString("0.###", CultureInfo.InvariantCulture); }

    static int Main()
    {
        string line;
        while ((line = Console.ReadLine()) != null)
        {
            if (line.Trim() == "") continue;
            var job = line.Split('\t');
            try { Console.WriteLine(job[0] + "\tok\t" + Convert(job[1], job[2])); }
            catch (Exception e) { Console.WriteLine(job[0] + "\terror\t" + e.GetType().Name + " " + e.Message.Split('\n')[0].Trim()); }
            Console.Out.Flush();
        }
        return 0;
    }

    static string Convert(string path, string target)
    {
        var spots = MessagePackHandler.LoadFromFile<SlimResult>(path).AlignmentSpotProperties;
        var peakFile = Path.Combine(Path.GetDirectoryName(path), Path.GetFileNameWithoutExtension(path) + "_PeakProperties" + Path.GetExtension(path));
        if (!File.Exists(peakFile)) peakFile = Path.ChangeExtension(peakFile, ".arf");
        int i = 0, found = 0;
        using (var writer = new StreamWriter(target + ".part", false, new System.Text.UTF8Encoding(false)))
        {
            writer.WriteLine("alignment_id\tfile_id\tfile_name\tpeak_id\tms2_scan\tce\tscans\tce_values");
            foreach (var block in MessagePackDefaultHandler.LoadIncrementalLargerListFromFile<List<SlimPeak>>(peakFile))
                foreach (var peaks in block)
                {
                    var spot = spots[i++];
                    var peak = peaks.FirstOrDefault(x => x.FileID == spot.RepresentativeFileID);
                    if (peak == null)
                    {
                        writer.WriteLine(spot.MasterAlignmentID + "\t" + spot.RepresentativeFileID + "\t\t\t\t\t0\t");
                        continue;
                    }
                    var energies = peak.MS2RawSpectrumID2CE ?? new Dictionary<int, double>();
                    var ce = "";
                    if (peak.MS2RawSpectrumID >= 0 && energies.TryGetValue(peak.MS2RawSpectrumID, out var value)) { ce = Text(value); found++; }
                    writer.WriteLine(string.Join("\t", spot.MasterAlignmentID, peak.FileID, peak.FileName, peak.MasterPeakID, peak.MS2RawSpectrumID, ce, energies.Count,
                        string.Join(";", energies.Values.Select(x => Math.Round(x, 3)).Distinct().OrderBy(x => x).Take(12).Select(Text))));
                }
        }
        if (i != spots.Count) throw new Exception("spots " + spots.Count + " but peak lists " + i);
        if (File.Exists(target)) File.Delete(target);
        File.Move(target + ".part", target);
        return i + "\t" + found;
    }
}
