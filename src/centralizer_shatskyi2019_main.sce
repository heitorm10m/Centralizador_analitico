// ----------------------------------------------------------------------
// ENTRADA DE COMPATIBILIDADE
// ----------------------------------------------------------------------
// Mantido para nao quebrar o caminho historico do arquivo principal.
// A execucao oficial agora acontece por scripts/run_main.sce.

mode(-1);
funcprot(0);

main_dir = get_absolute_file_path();
project_root = fullpath(fullfile(main_dir, ".."));
run_file = fullpath(fullfile(project_root, "scripts", "run_main.sce"));

if ~isfile(run_file) then
    error("Arquivo de execucao nao encontrado: " + run_file);
end

exec(run_file, -1);
