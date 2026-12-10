using System;
using System.Diagnostics;
using System.IO;
using System.Windows.Forms;

internal static class WingCADLauncher
{
    private static string Quote(string value) { return "\"" + value + "\""; }

    [STAThread]
    private static int Main(string[] args)
    {
        bool check = args.Length == 1 && args[0] == "--check";
        try
        {
            string root = AppDomain.CurrentDomain.BaseDirectory;
            string profile = Environment.GetEnvironmentVariable("USERPROFILE");
            if (String.IsNullOrEmpty(profile)) profile = Environment.GetFolderPath(Environment.SpecialFolder.UserProfile);
            string python = Path.Combine(profile,
                @"miniconda3\envs\wingcad\pythonw.exe");
            string script = Path.Combine(root, @"tools\launch_wingcad.py");
            if (!File.Exists(python)) throw new FileNotFoundException("WingCAD Python environment not found.", python);
            if (!File.Exists(script)) throw new FileNotFoundException("Keep this executable in the WingCAD project folder.", script);
            string arguments = Quote(script);
            bool simulation = Path.GetFileNameWithoutExtension(Application.ExecutablePath).EndsWith("Simulation", StringComparison.OrdinalIgnoreCase);
            if (simulation)
            {
                string project = Path.Combine(root, @"examples\08_weber_swept_wing.wingcad");
                string savedCase = Path.Combine(root, @"exports\flowpanel\weber\parent_cross_20261101\c183_s81\wingcad_view\case.toml");
                if (!File.Exists(project) || !File.Exists(savedCase) ||
                    !File.Exists(Path.Combine(Path.GetDirectoryName(savedCase), @"results\wing_C.vtk")) ||
                    !File.Exists(Path.Combine(Path.GetDirectoryName(savedCase), @"results\coefficients.toml")))
                    throw new FileNotFoundException("Saved Weber simulation not found. Open WingCAD.exe and use Open case.");
                arguments += " --project " + Quote(project) + " --case " + Quote(savedCase);
            }
            if (check) return 0;
            Process.Start(new ProcessStartInfo(python, arguments) {
                WorkingDirectory = root, UseShellExecute = false, CreateNoWindow = true
            });
            return 0;
        }
        catch (Exception error)
        {
            if (!check) MessageBox.Show(error.Message, "WingCAD launcher", MessageBoxButtons.OK, MessageBoxIcon.Error);
            return 1;
        }
    }
}
