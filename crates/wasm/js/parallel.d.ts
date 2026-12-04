export interface ParallelStatus {
  parallel: boolean;
  threads: number;
  reason: string | null;
}
export declare function initParallel(
  initThreadPool: (threads: number) => Promise<unknown>,
  options?: { threads?: number; force?: boolean },
): Promise<ParallelStatus>;
